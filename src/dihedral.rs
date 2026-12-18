//! Interactive dihedral rotation: the side of the bond the anchor atom is *not*
//! on rotates.

use crate::geom3d::{self, Dof};
use openbabel::Molecule;

/// What the user has picked in the 3D view for a rotation.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Selection {
    /// The atom that must not move.
    pub anchor: Option<u32>,
    /// The bond to turn about, as a 0-based index into `Molecule::bonds()`.
    pub bond: Option<u32>,
}

impl Selection {
    pub fn is_armed(&self) -> bool {
        self.anchor.is_some() && self.bond.is_some()
    }

    pub fn clear(&mut self) {
        *self = Self::default();
    }
}

/// A bond oriented so the anchor's side stays fixed.
#[derive(Debug)]
pub struct Rotation {
    dof: Dof,
    /// Neighbours of the fixed and moving ends that define the reported torsion.
    reference: Option<(u32, u32)>,
}

/// Why a bond cannot be rotated.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Reject {
    NoSuchBond,
    /// Ring, multiple or terminal bond — `Bond::is_rotor()` said no.
    NotRotatable,
    /// The anchor is in a different fragment.
    AnchorNotAttached,
}

impl Reject {
    pub fn message(self) -> &'static str {
        match self {
            Reject::NoSuchBond => "その結合は存在しません。",
            Reject::NotRotatable => "この結合は回転できません（環内・多重結合・末端のいずれか）。",
            Reject::AnchorNotAttached => "アンカー原子がこの結合と繋がっていません。",
        }
    }
}

impl Rotation {
    /// Resolve `bond` into a rotation that holds `anchor` still.
    pub fn resolve(mol: &Molecule, bond: u32, anchor: u32) -> Result<Self, Reject> {
        let Some(b) = mol.bond(bond) else {
            return Err(Reject::NoSuchBond);
        };
        if !b.is_rotor() {
            return Err(Reject::NotRotatable);
        }
        let (mut begin, mut end) = (b.begin_atom_index(), b.end_atom_index());

        // `find_children(begin, end)` is `end`'s side. Being `end` itself also
        // swaps: `end` would not move, but its fragment would.
        if anchor == end || mol.find_children(begin, end).contains(&anchor) {
            std::mem::swap(&mut begin, &mut end);
        } else if anchor != begin && !mol.find_children(end, begin).contains(&anchor) {
            return Err(Reject::AnchorNotAttached);
        }

        let dof = Dof::new(mol, begin, end).ok_or(Reject::NotRotatable)?;
        Ok(Self {
            reference: reference_atoms(mol, begin, end),
            dof,
        })
    }

    /// The current torsion in degrees, or `None` for a bond with no substituent
    /// on one side to measure against.
    pub fn angle_degrees(&self, mol: &Molecule) -> Option<f64> {
        let (a, d) = self.reference?;
        Some(mol.torsion(a, self.dof.b, self.dof.c, d))
    }

    pub fn moving_atoms(&self) -> &[u32] {
        &self.dof.moving
    }

    /// `coords` turned by `degrees`; the molecule is not touched.
    pub fn rotated(&self, coords: &[[f64; 3]], degrees: f64) -> Vec<[f64; 3]> {
        let mut out = coords.to_vec();
        self.dof.apply(&mut out, degrees.to_radians());
        out
    }
}

/// A neighbour of each endpoint, other than the other endpoint, preferring the
/// heaviest so the angle matches the one a chemist would quote.
fn reference_atoms(mol: &Molecule, b: u32, c: u32) -> Option<(u32, u32)> {
    let pick = |centre: u32, exclude: u32| -> Option<u32> {
        let atom = mol.atom(centre)?;
        let mut best: Option<(u32, u32)> = None; // (atomic number, index)
        for n in atom.neighbors() {
            let idx = n.index();
            if idx == exclude {
                continue;
            }
            let z = n.atomic_number();
            if best.is_none_or(|(bz, _)| z > bz) {
                best = Some((z, idx));
            }
        }
        best.map(|(_, idx)| idx)
    };
    Some((pick(b, c)?, pick(c, b)?))
}

/// Write `coords` back to the molecule.
pub fn commit(mol: &mut Molecule, coords: &[[f64; 3]]) -> Result<(), String> {
    if mol.set_coordinates(&geom3d::flatten(coords)) {
        Ok(())
    } else {
        Err("座標の書き戻しに失敗しました。".to_string())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bridge::coordinates;

    fn butane() -> Molecule {
        let mut mol = Molecule::parse("CCCC", "smi").expect("parse");
        assert!(mol.generate_3d(), "gen3d");
        mol
    }

    /// Found by scanning: atom and bond order after `generate_3d` is not fixed.
    fn central_bond(mol: &Molecule) -> u32 {
        mol.bonds()
            .find(|b| b.is_rotor())
            .map(|b| b.index())
            .expect("butane has a rotatable bond")
    }

    /// Turning the wrong half would still change the torsion correctly, so
    /// the anchor's side is checked directly.
    #[test]
    fn anchor_side_does_not_move() {
        let _ob = crate::test_support::ob_guard();
        let mol = butane();
        let bond = central_bond(&mol);
        let anchor = mol.bond(bond).expect("bond").begin_atom_index();

        let rot = Rotation::resolve(&mol, bond, anchor).expect("resolve");
        let before = coordinates(&mol);
        let after = rot.rotated(&before, 60.0);

        let moving = rot.moving_atoms();
        assert!(
            !moving.contains(&anchor),
            "the anchor itself must never be in the moving set"
        );
        for i in 0..before.len() as u32 {
            if moving.contains(&i) {
                continue;
            }
            assert_eq!(
                before[i as usize], after[i as usize],
                "atom {i} is on the anchor's side but moved"
            );
        }
    }

    /// Measured by OpenBabel, which pins the sign convention to
    /// `Molecule::torsion`.
    #[test]
    fn rotating_changes_the_torsion_by_that_much() {
        let _ob = crate::test_support::ob_guard();
        let mut mol = butane();
        let bond = central_bond(&mol);
        let anchor = mol.bond(bond).expect("bond").begin_atom_index();
        let rot = Rotation::resolve(&mol, bond, anchor).expect("resolve");

        let before = rot.angle_degrees(&mol).expect("torsion");
        let coords = rot.rotated(&coordinates(&mol), 60.0);
        commit(&mut mol, &coords).expect("commit");
        let after = rot.angle_degrees(&mol).expect("torsion");

        // Signed: the angle box turns by `target - current`.
        let delta = (after - before + 540.0).rem_euclid(360.0) - 180.0;
        assert!(
            (delta - 60.0).abs() < 1e-6,
            "expected +60 degrees, got {delta}"
        );
    }

    #[test]
    fn ring_bonds_are_rejected() {
        let _ob = crate::test_support::ob_guard();
        let mut mol = Molecule::parse("c1ccccc1", "smi").expect("parse");
        assert!(mol.generate_3d(), "gen3d");

        let ring_bond = mol
            .bonds()
            .find(|b| b.is_in_ring())
            .map(|b| b.index())
            .expect("benzene has ring bonds");
        assert_eq!(
            Rotation::resolve(&mol, ring_bond, 0).unwrap_err(),
            Reject::NotRotatable
        );
    }

    #[test]
    fn rotation_preserves_bond_lengths() {
        let _ob = crate::test_support::ob_guard();
        let mut mol = butane();
        let bond = central_bond(&mol);
        let anchor = mol.bond(bond).expect("bond").begin_atom_index();
        let rot = Rotation::resolve(&mol, bond, anchor).expect("resolve");

        let before: Vec<f64> = mol.bonds().map(|b| b.length()).collect();
        let coords = rot.rotated(&coordinates(&mol), 137.0);
        commit(&mut mol, &coords).expect("commit");
        let after: Vec<f64> = mol.bonds().map(|b| b.length()).collect();

        for (i, (x, y)) in before.iter().zip(&after).enumerate() {
            assert!((x - y).abs() < 1e-9, "bond {i}: {x} -> {y}");
        }
    }
}
