//! Geometry and graph primitives for `dihedral.rs` and `ik.rs`. They work on a
//! plain coordinate array so OpenBabel's global lock stays out of inner loops.

use openbabel::Molecule;

/// Pairs closer than this fraction of their summed van der Waals radii clash.
/// Hydrogen bonds sit around 0.8, so a higher value would flag them.
const CLASH_FACTOR: f64 = 0.75;

/// Out-of-plane distance, in Å, above which a structure counts as 3D: well over
/// the rounding of a file with three decimals.
const PLANAR_TOLERANCE: f64 = 0.01;

pub fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

/// `a − s·b`.
pub fn sub_scaled(a: [f64; 3], b: [f64; 3], s: f64) -> [f64; 3] {
    [a[0] - s * b[0], a[1] - s * b[1], a[2] - s * b[2]]
}

pub fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

pub fn norm(a: [f64; 3]) -> f64 {
    dot(a, a).sqrt()
}

pub fn distance(a: [f64; 3], b: [f64; 3]) -> f64 {
    norm(sub(a, b))
}

/// Unit vector, or `None` for a zero-length or non-finite one. (`n < 1e-12`
/// alone is false for NaN.)
pub fn unit(a: [f64; 3]) -> Option<[f64; 3]> {
    let n = norm(a);
    if !n.is_finite() || n < 1e-12 {
        return None;
    }
    Some([a[0] / n, a[1] / n, a[2] / n])
}

/// Rotate `moving` about the axis through `origin` along `axis_unit` (which must
/// be normalized) by `radians`, in place. Rodrigues' rotation formula.
pub fn rotate_about_axis(
    coords: &mut [[f64; 3]],
    moving: &[u32],
    origin: [f64; 3],
    axis_unit: [f64; 3],
    radians: f64,
) {
    let (s, c) = radians.sin_cos();
    for &i in moving {
        let p = coords[i as usize];
        let v = sub(p, origin);
        let par = dot(v, axis_unit);
        // Only the part of v perpendicular to the axis turns.
        let perp = sub_scaled(v, axis_unit, par);
        let tang = cross(axis_unit, perp);
        coords[i as usize] = [
            origin[0] + par * axis_unit[0] + c * perp[0] + s * tang[0],
            origin[1] + par * axis_unit[1] + c * perp[1] + s * tang[1],
            origin[2] + par * axis_unit[2] + c * perp[2] + s * tang[2],
        ];
    }
}

/// Neighbour lists, built from the bond table in one FFI pass.
pub fn adjacency(mol: &Molecule) -> Vec<Vec<u32>> {
    let n = mol.num_atoms() as usize;
    let mut adj = vec![Vec::new(); n];
    for b in mol.bonds() {
        let (i, j) = (b.begin_atom_index() as usize, b.end_atom_index() as usize);
        if i < n && j < n {
            adj[i].push(j as u32);
            adj[j].push(i as u32);
        }
    }
    adj
}

/// Fewest-bonds path from `a` to `b`, both included, or `None` when they are in
/// different fragments.
pub fn shortest_path(adj: &[Vec<u32>], a: u32, b: u32) -> Option<Vec<u32>> {
    if a as usize >= adj.len() || b as usize >= adj.len() {
        return None;
    }
    if a == b {
        return Some(vec![a]);
    }

    let mut prev = vec![u32::MAX; adj.len()];
    let mut queue = std::collections::VecDeque::from([a]);
    prev[a as usize] = a;

    while let Some(cur) = queue.pop_front() {
        for &next in &adj[cur as usize] {
            if prev[next as usize] != u32::MAX {
                continue;
            }
            prev[next as usize] = cur;
            if next == b {
                let mut path = vec![b];
                let mut walk = b;
                while walk != a {
                    walk = prev[walk as usize];
                    path.push(walk);
                }
                path.reverse();
                return Some(path);
            }
            queue.push_back(next);
        }
    }
    None
}

/// One rotatable degree of freedom: turning `moving` (`c`'s side, endpoints
/// excluded) about the `b`–`c` axis.
#[derive(Clone, Debug)]
pub struct Dof {
    pub b: u32,
    pub c: u32,
    pub moving: Vec<u32>,
}

impl Dof {
    /// `None` when `b` and `c` are not separable, i.e. a ring bond.
    pub fn new(mol: &Molecule, b: u32, c: u32) -> Option<Self> {
        let moving = mol.find_children(b, c);
        if moving.contains(&b) {
            return None;
        }
        Some(Self { b, c, moving })
    }

    pub fn apply(&self, coords: &mut [[f64; 3]], radians: f64) {
        let Some(axis) = unit(sub(coords[self.c as usize], coords[self.b as usize])) else {
            return;
        };
        rotate_about_axis(coords, &self.moving, coords[self.b as usize], axis, radians);
    }
}

/// Two atoms closer than their van der Waals radii allow; `distance` in Å.
#[derive(Clone, Copy, Debug)]
pub struct Clash {
    pub a: u32,
    pub b: u32,
    pub distance: f64,
}

/// Overlapping atom pairs, worst first. 1-2 and 1-3 pairs are skipped (no
/// rotation changes them); 1-4 pairs are kept, as torsions move them.
pub fn clashes(mol: &Molecule, coords: &[[f64; 3]]) -> Vec<Clash> {
    let n = coords.len();
    let radii: Vec<f64> = mol
        .atoms()
        .map(|a| openbabel::elements::vdw_radius(a.atomic_number()))
        .collect();
    if radii.len() != n {
        return Vec::new();
    }
    let atoms: Vec<_> = mol.atoms().collect();

    let mut out = Vec::new();
    for i in 0..n {
        for j in (i + 1)..n {
            let limit = CLASH_FACTOR * (radii[i] + radii[j]);
            let d = distance(coords[i], coords[j]);
            if d >= limit {
                continue;
            }
            let (ai, aj) = (&atoms[i], &atoms[j]);
            if ai.is_connected(aj) || ai.is_one_three(aj) {
                continue;
            }
            out.push(Clash {
                a: i as u32,
                b: j as u32,
                distance: d,
            });
        }
    }
    out.sort_by(|x, y| x.distance.total_cmp(&y.distance));
    out
}

/// Whether every atom lies in one plane (any plane, not just xy), to within
/// `PLANAR_TOLERANCE`. A 2D sketch saved as Mol2 or SDF still claims `has_3d()`.
pub fn is_planar(coords: &[[f64; 3]]) -> bool {
    if coords.len() < 4 {
        return true; // three points always share a plane
    }
    let n = coords.len() as f64;
    let centre = coords.iter().fold([0.0; 3], |acc, p| {
        [acc[0] + p[0] / n, acc[1] + p[1] / n, acc[2] + p[2] / n]
    });

    // Normal: the farthest offset crossed with the one most perpendicular to it.
    let offsets: Vec<[f64; 3]> = coords.iter().map(|p| sub(*p, centre)).collect();
    let Some(first) = offsets
        .iter()
        .max_by(|a, b| norm(**a).total_cmp(&norm(**b)))
        .copied()
        .and_then(unit)
    else {
        return true; // every atom at the same point
    };

    let mut normal = None;
    let mut best = 0.0;
    for v in &offsets {
        let n = cross(first, *v);
        let len = norm(n);
        if len > best {
            best = len;
            normal = unit(n);
        }
    }
    let Some(normal) = normal else {
        return true; // collinear
    };

    offsets
        .iter()
        .all(|v| dot(*v, normal).abs() < PLANAR_TOLERANCE)
}

/// Flatten to the `[x0, y0, z0, x1, …]` layout `Molecule::set_coordinates` wants.
pub fn flatten(coords: &[[f64; 3]]) -> Vec<f64> {
    coords.iter().flat_map(|p| p.iter().copied()).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_direction_that_is_not_a_number_has_no_unit_vector() {
        assert_eq!(unit([f64::NAN, 0.0, 0.0]), None);
        assert_eq!(unit([0.0, f64::INFINITY, 0.0]), None);
        assert_eq!(unit([0.0, 0.0, 0.0]), None, "no direction at all");
        assert!(unit([3.0, 0.0, 4.0]).is_some());
    }

    /// Pins the sign convention against a hand-computable case.
    #[test]
    fn quarter_turn_about_z() {
        let mut coords = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]];
        rotate_about_axis(
            &mut coords,
            &[1],
            [0.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            std::f64::consts::FRAC_PI_2,
        );
        assert!(
            distance(coords[1], [0.0, 1.0, 0.0]) < 1e-12,
            "{:?}",
            coords[1]
        );
        assert_eq!(coords[0], [0.0, 0.0, 0.0], "an atom not in the set moved");
    }

    #[test]
    fn a_flat_structure_is_recognised() {
        let flat = [
            [0.0, 0.0, 0.0],
            [1.5, 0.0, 0.0],
            [1.5, 1.5, 0.0],
            [0.0, 1.5, 0.0],
            [3.0, 0.7, 0.0],
        ];
        assert!(is_planar(&flat));

        let tilted: Vec<[f64; 3]> = flat.iter().map(|p| [p[0], p[1], p[0] * 0.5]).collect();
        assert!(is_planar(&tilted), "a tilted plane is still a plane");
    }

    #[test]
    fn a_real_conformation_is_not_planar() {
        let _ob = crate::test_support::ob_guard();
        let mut mol = openbabel::Molecule::parse("CCCC", "smi").expect("parse");
        assert!(mol.generate_3d(), "gen3d");
        assert!(!is_planar(&crate::bridge::coordinates(&mol)));
    }

    #[test]
    fn shortest_path_follows_the_chain() {
        let _ob = crate::test_support::ob_guard();
        let mut mol = openbabel::Molecule::parse("CCCC", "smi").expect("parse");
        assert!(mol.generate_3d(), "gen3d");
        let adj = adjacency(&mol);

        let carbons: Vec<u32> = mol
            .atoms()
            .filter(|a| a.atomic_number() == 6)
            .map(|a| a.index())
            .collect();
        let path = shortest_path(&adj, carbons[0], carbons[3]).expect("connected");
        assert_eq!(path.len(), 4, "butane's carbons are four bonds end to end");
        assert_eq!(path.first(), Some(&carbons[0]));
        assert_eq!(path.last(), Some(&carbons[3]));
    }
}
