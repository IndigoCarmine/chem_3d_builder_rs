//! Inverse kinematics for a pair of atoms: turn the rotatable bonds between
//! them until their separation meets a goal.
//!
//! Cyclic coordinate descent, each degree of freedom solved in closed form.
//! Rotating a bond moves atom `b` on a circle about the axis `û` through `p`,
//! so with the fixed atom `a`:
//!
//! ```text
//! v  = b − p            v∥ = (v·û)û         v⊥ = v − v∥
//! w  = a − p − v∥
//! d²(φ) = C − 2R·cos(φ − α)
//!   C = |w|² + |v⊥|²    P = w·v⊥            Q = w·(û × v⊥)
//!   R = √(P² + Q²)      α = atan2(Q, P)
//! ```
//!
//! One rotation spans `[√(C−2R), √(C+2R)]`, with the extremes at `φ = α` and
//! `φ = α + π`.

use crate::geom3d::{self, Dof};
use openbabel::Molecule;

/// How close `Goal::Distance` must get, in Å.
const TOLERANCE: f64 = 1e-4;
/// Stop once a sweep improves the objective by less than this.
const MIN_IMPROVEMENT: f64 = 1e-9;
const MAX_SWEEPS: usize = 200;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Goal {
    /// Å.
    Distance(f64),
    AsFarAsPossible,
    AsCloseAsPossible,
}

/// Why a request could not be set up. An unreachable target is not an error.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Error {
    SameAtom,
    /// The two atoms are in different fragments.
    NotConnected,
    /// Every bond between them is a ring bond, a multiple bond or terminal.
    NoRotatableBond,
}

impl Error {
    pub fn message(self) -> &'static str {
        match self {
            Error::SameAtom => "同じ原子が2回選ばれています。",
            Error::NotConnected => "2つの原子は繋がっていません。",
            Error::NoRotatableBond => {
                "この2原子の間に回転できる結合がありません（環内・多重結合のみ）。"
            }
        }
    }
}

#[derive(Debug)]
pub struct Solution {
    /// Not yet written to the molecule.
    pub coords: Vec<[f64; 3]>,
    pub start: f64,
    pub achieved: f64,
    /// `Goal::Distance` was not met; `achieved` is the closest reached.
    pub unreachable: bool,
    /// Estimated (min, max) separation these bonds can reach.
    pub reach: (f64, f64),
    pub sweeps: usize,
}

/// The rotatable bonds on the shortest path between `a` and `b`, oriented so
/// `b` is on the moving side.
fn degrees_of_freedom(mol: &Molecule, a: u32, b: u32) -> Result<Vec<Dof>, Error> {
    if a == b {
        return Err(Error::SameAtom);
    }
    let adj = geom3d::adjacency(mol);
    let path = geom3d::shortest_path(&adj, a, b).ok_or(Error::NotConnected)?;

    let mut dofs = Vec::new();
    for pair in path.windows(2) {
        let (u, v) = (pair[0], pair[1]);
        let Some(bond) = mol.bond_between(u, v) else {
            continue;
        };
        if !bond.is_rotor() {
            continue;
        }
        if let Some(dof) = Dof::new(mol, u, v)
            && dof.moving.contains(&b)
        {
            dofs.push(dof);
        }
    }
    if dofs.is_empty() {
        return Err(Error::NoRotatableBond);
    }
    Ok(dofs)
}

/// `(C, R, α)` from the module docs, or `None` when rotating `dof` cannot change
/// the distance.
fn response(coords: &[[f64; 3]], dof: &Dof, a: u32, b: u32) -> Option<(f64, f64, f64)> {
    let p = coords[dof.b as usize];
    let axis = geom3d::unit(geom3d::sub(coords[dof.c as usize], p))?;

    let v = geom3d::sub(coords[b as usize], p);
    let par = geom3d::dot(v, axis);
    let perp = [
        v[0] - par * axis[0],
        v[1] - par * axis[1],
        v[2] - par * axis[2],
    ];
    let w = {
        let t = geom3d::sub(coords[a as usize], p);
        [
            t[0] - par * axis[0],
            t[1] - par * axis[1],
            t[2] - par * axis[2],
        ]
    };

    let c = geom3d::dot(w, w) + geom3d::dot(perp, perp);
    let p_term = geom3d::dot(w, perp);
    let q_term = geom3d::dot(w, geom3d::cross(axis, perp));
    let r = (p_term * p_term + q_term * q_term).sqrt();
    if r < 1e-12 {
        return None;
    }
    Some((c, r, q_term.atan2(p_term)))
}

/// Fold an angle into `[-π, π)`.
fn wrap(radians: f64) -> f64 {
    let x = (radians + std::f64::consts::PI).rem_euclid(std::f64::consts::TAU);
    x - std::f64::consts::PI
}

/// The rotation this degree of freedom should take. A target out of this bond's
/// range goes to the nearer extreme; the next bond takes up the rest.
fn best_angle(goal: Goal, c: f64, r: f64, alpha: f64) -> f64 {
    match goal {
        Goal::AsCloseAsPossible => wrap(alpha),
        Goal::AsFarAsPossible => wrap(alpha + std::f64::consts::PI),
        Goal::Distance(target) => {
            let cos_theta = (c - target * target) / (2.0 * r);
            if cos_theta.abs() <= 1.0 {
                let theta = cos_theta.acos();
                // α ± θ: take the smaller turn.
                let (x, y) = (wrap(alpha + theta), wrap(alpha - theta));
                if x.abs() <= y.abs() { x } else { y }
            } else if cos_theta > 1.0 {
                // Target shorter than this bond can reach.
                wrap(alpha)
            } else {
                wrap(alpha + std::f64::consts::PI)
            }
        }
    }
}

fn objective(goal: Goal, d: f64) -> f64 {
    match goal {
        Goal::Distance(target) => (d - target).abs(),
        Goal::AsFarAsPossible => -d,
        Goal::AsCloseAsPossible => d,
    }
}

/// Solve for `goal` between atoms `a` and `b`, starting from `coords`. `mol` is
/// read for connectivity only.
pub fn solve(
    mol: &Molecule,
    coords: &[[f64; 3]],
    a: u32,
    b: u32,
    goal: Goal,
) -> Result<Solution, Error> {
    let dofs = degrees_of_freedom(mol, a, b)?;
    let mut coords = coords.to_vec();
    let start = geom3d::distance(coords[a as usize], coords[b as usize]);

    let mut sweeps = 0;
    let mut best = objective(goal, start);

    while sweeps < MAX_SWEEPS {
        sweeps += 1;

        for dof in &dofs {
            let Some((c, r, alpha)) = response(&coords, dof, a, b) else {
                continue;
            };
            let angle = best_angle(goal, c, r, alpha);
            if angle.abs() > 1e-12 {
                dof.apply(&mut coords, angle);
            }
        }

        let d = geom3d::distance(coords[a as usize], coords[b as usize]);
        if let Goal::Distance(target) = goal
            && (d - target).abs() < TOLERANCE
        {
            break;
        }
        let score = objective(goal, d);
        let improved = best - score;
        best = score;
        if improved < MIN_IMPROVEMENT {
            break;
        }
    }

    let achieved = geom3d::distance(coords[a as usize], coords[b as usize]);
    let unreachable = matches!(goal, Goal::Distance(t) if (achieved - t).abs() >= TOLERANCE);

    Ok(Solution {
        reach: reach(&coords, &dofs, a, b),
        coords,
        start,
        achieved,
        unreachable,
        sweeps,
    })
}

/// A single-sweep estimate (not a bound) of the separations these degrees of
/// freedom can produce.
fn reach(coords: &[[f64; 3]], dofs: &[Dof], a: u32, b: u32) -> (f64, f64) {
    let sweep = |goal: Goal| {
        let mut work = coords.to_vec();
        for dof in dofs {
            if let Some((c, r, alpha)) = response(&work, dof, a, b) {
                dof.apply(&mut work, best_angle(goal, c, r, alpha));
            }
        }
        geom3d::distance(work[a as usize], work[b as usize])
    };
    let lo = sweep(Goal::AsCloseAsPossible);
    let hi = sweep(Goal::AsFarAsPossible);
    (lo.min(hi), lo.max(hi))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bridge::coordinates;
    use crate::dihedral::commit;

    fn pentane() -> Molecule {
        let mut mol = Molecule::parse("CCCCC", "smi").expect("parse");
        assert!(mol.generate_3d(), "gen3d");
        mol
    }

    fn chain_ends(mol: &Molecule) -> (u32, u32) {
        let carbons: Vec<u32> = mol
            .atoms()
            .filter(|a| a.atomic_number() == 6)
            .map(|a| a.index())
            .collect();
        (carbons[0], *carbons.last().expect("carbons"))
    }

    #[test]
    fn far_is_farther_than_close() {
        let _ob = crate::test_support::ob_guard();
        let mol = pentane();
        let (a, b) = chain_ends(&mol);
        let coords = coordinates(&mol);

        let far = solve(&mol, &coords, a, b, Goal::AsFarAsPossible).expect("far");
        let close = solve(&mol, &coords, a, b, Goal::AsCloseAsPossible).expect("close");

        assert!(
            far.achieved > close.achieved + 1.0,
            "far {} vs close {}",
            far.achieved,
            close.achieved
        );
        assert!(far.achieved >= far.start, "far should not shorten the pair");
        assert!(
            close.achieved <= close.start,
            "close should not lengthen the pair"
        );
    }

    #[test]
    fn a_reachable_distance_is_hit_exactly() {
        let _ob = crate::test_support::ob_guard();
        let mol = pentane();
        let (a, b) = chain_ends(&mol);
        let coords = coordinates(&mol);

        let lo = solve(&mol, &coords, a, b, Goal::AsCloseAsPossible)
            .expect("close")
            .achieved;
        let hi = solve(&mol, &coords, a, b, Goal::AsFarAsPossible)
            .expect("far")
            .achieved;
        let target = 0.5 * (lo + hi);

        let got = solve(&mol, &coords, a, b, Goal::Distance(target)).expect("target");
        assert!(
            !got.unreachable,
            "midpoint of the range should be reachable"
        );
        assert!(
            (got.achieved - target).abs() < 1e-3,
            "asked {target}, got {}",
            got.achieved
        );
    }

    #[test]
    fn an_impossible_distance_is_reported() {
        let _ob = crate::test_support::ob_guard();
        let mol = pentane();
        let (a, b) = chain_ends(&mol);
        let coords = coordinates(&mol);

        let got = solve(&mol, &coords, a, b, Goal::Distance(50.0)).expect("solve");
        assert!(got.unreachable, "50 Å is out of reach for pentane");
        assert!(got.achieved < 10.0, "achieved {}", got.achieved);
        assert!(got.reach.0 < got.reach.1);
    }

    #[test]
    fn solving_only_rotates() {
        let _ob = crate::test_support::ob_guard();
        let mut mol = pentane();
        let (a, b) = chain_ends(&mol);
        let before: Vec<f64> = mol.bonds().map(|x| x.length()).collect();

        let solution =
            solve(&mol, &coordinates(&mol), a, b, Goal::AsCloseAsPossible).expect("solve");
        commit(&mut mol, &solution.coords).expect("commit");

        let after: Vec<f64> = mol.bonds().map(|x| x.length()).collect();
        for (i, (x, y)) in before.iter().zip(&after).enumerate() {
            assert!((x - y).abs() < 1e-9, "bond {i}: {x} -> {y}");
        }
    }

    #[test]
    fn a_rigid_path_is_rejected() {
        let _ob = crate::test_support::ob_guard();
        let mut mol = Molecule::parse("c1ccccc1", "smi").expect("parse");
        assert!(mol.generate_3d(), "gen3d");
        let carbons: Vec<u32> = mol
            .atoms()
            .filter(|x| x.atomic_number() == 6)
            .map(|x| x.index())
            .collect();

        let err = solve(
            &mol,
            &coordinates(&mol),
            carbons[0],
            carbons[3],
            Goal::AsFarAsPossible,
        )
        .unwrap_err();
        assert_eq!(err, Error::NoRotatableBond);
    }
}
