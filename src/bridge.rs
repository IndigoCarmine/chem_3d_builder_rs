//! 2D editor structure → OpenBabel molecule → 3D viewer molecule.
//!
//! The 2D structure (no hydrogens, z = 0) reaches OpenBabel as an MDL mol block
//! rather than through `add_atom`/`add_bond`: only the MDL reader assigns
//! implicit hydrogens from valence (and charge), which `add_hydrogens` needs.
//! OpenBabel then builds the 3D geometry and stays the source of truth.

use chembuider_rs::BondOrder;
use openbabel::Molecule;

fn order_num(o: &BondOrder) -> u32 {
    match o {
        BondOrder::Single => 1,
        BondOrder::Double => 2,
        BondOrder::Triple => 3,
    }
}

/// Serialize the editor's structure as an MDL V2000 mol block. The valence
/// field stays 0, so OpenBabel fills the default valence with hydrogens.
fn mol_block(src: &chembuider_rs::Molecule) -> String {
    let mut s = String::new();
    // Title / program / comment lines.
    s.push_str("\n  chem_3d_builder_rs\n\n");
    s.push_str(&format!(
        "{:>3}{:>3}  0  0  0  0  0  0  0  0999 V2000\n",
        src.atoms.len(),
        src.bonds.len()
    ));

    for a in &src.atoms {
        s.push_str(&format!(
            "{:>10.4}{:>10.4}{:>10.4} {:<3} 0  0  0  0  0  0  0  0  0  0  0  0\n",
            a.pos[0] as f64, a.pos[1] as f64, 0.0, a.element,
        ));
    }

    // Bond block indices are 1-based positions in the atom block above.
    let index_of = |id: u32| src.atoms.iter().position(|a| a.id == id).map(|i| i + 1);
    for b in &src.bonds {
        let (Some(i), Some(j)) = (index_of(b.begin), index_of(b.end)) else {
            continue;
        };
        s.push_str(&format!(
            "{:>3}{:>3}{:>3}  0  0  0  0\n",
            i,
            j,
            order_num(&b.order)
        ));
    }

    // `M  CHG` lines rather than the legacy charge column, eight per line.
    let charged: Vec<(usize, i8)> = src
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, a)| a.charge != 0)
        .map(|(i, a)| (i + 1, a.charge))
        .collect();
    for chunk in charged.chunks(8) {
        s.push_str(&format!("M  CHG{:>3}", chunk.len()));
        for (idx, charge) in chunk {
            s.push_str(&format!("{idx:>4}{charge:>4}"));
        }
        s.push('\n');
    }

    s.push_str("M  END\n");
    s
}

/// A converted structure, and anything the caller should tell the user about it.
pub struct Converted {
    pub mol: Molecule,
    /// Atoms are closer than they should be; the molecule is still usable.
    pub warning: Option<String>,
}

/// Convert the editor's 2D structure into a 3D OpenBabel molecule with explicit
/// hydrogens. A geometry is accepted only if force field `ff_id` gives it a
/// usable energy.
pub fn to_ob_molecule(src: &chembuider_rs::Molecule, ff_id: &str) -> Result<Converted, String> {
    if src.atoms.is_empty() {
        return Err("構造が空です。まず左側で原子を描いてください。".to_string());
    }

    // Otherwise the bad symbol surfaces as a vaguer parse failure.
    for a in &src.atoms {
        if openbabel::elements::atomic_number(&a.element) == 0 {
            return Err(format!("未知の元素記号です: {}", a.element));
        }
    }

    // Overlapping atoms send OpenBabel's builder to NaN; name the cause instead.
    if let Some((a, b)) = coincident_atoms(src) {
        return Err(format!(
            "原子 {a} と {b} がほぼ同じ位置にあります。重なった原子を削除してください。"
        ));
    }

    let block = mol_block(src);

    // OpenBabel's builder is random and fails on some ordinary structures (about
    // one attempt in eight for 5-benzylidenebarbituric acid), so retry. Each
    // attempt re-parses: a failed `generate_3d` leaves the molecule broken.
    const ATTEMPTS: usize = 5;
    let mut last_err = String::new();
    // The first cramped but usable structure, returned if none is clean.
    let mut fallback: Option<(Molecule, String)> = None;

    for _ in 0..ATTEMPTS {
        let mut mol =
            Molecule::parse(&block, "mol").map_err(|e| format!("構造の解釈に失敗しました: {e}"))?;

        mol.add_hydrogens();
        if !mol.generate_3d() {
            last_err = "3D 構造の生成に失敗しました。".to_string();
            continue;
        }

        let note = match inspect_geometry(&mol) {
            Geometry::Clean => None,
            Geometry::Cramped(msg) => Some(msg),
            Geometry::Unusable(msg) => {
                last_err = msg;
                continue;
            }
        };

        // About one clean-looking build in two hundred still has an energy of 1e8.
        if !energy_is_usable(&mol, ff_id) {
            last_err = "3D 構造の生成に失敗しました（エネルギーが異常な値になりました）。\
                        もう一度お試しください。"
                .to_string();
            continue;
        }

        match note {
            None => return Ok(Converted { mol, warning: None }),
            Some(msg) => {
                last_err = msg.clone();
                fallback.get_or_insert((mol, msg));
            }
        }
    }

    if let Some((mol, msg)) = fallback {
        return Ok(Converted {
            mol,
            warning: Some(format!(
                "{msg}\n「▶ MM 最小化」で解消できることがあります。"
            )),
        });
    }

    Err(format!(
        "{last_err}\n（{ATTEMPTS} 回試行しました。もう一度お試しいただくか、2D 構造を描き直してください。）"
    ))
}

/// Hand-drawn structures land in the tens or hundreds of kJ/mol; failed builds
/// at 1e6 and above.
const ENERGY_CEILING: f64 = 1.0e5;

/// `Molecule::energy` can return `Some(NaN)` or `Some(inf)`.
fn energy_is_usable(mol: &Molecule, ff_id: &str) -> bool {
    mol.energy(ff_id)
        .is_some_and(|e| e.is_finite() && e.abs() <= ENERGY_CEILING)
}

enum Geometry {
    Clean,
    /// Non-bonded atoms closer than any real contact; minimizing fixes it.
    Cramped(String),
    Unusable(String),
}

/// Element symbol plus 1-based index, e.g. `C9`.
pub fn atom_label(mol: &Molecule, index: u32) -> String {
    match mol.atom(index) {
        Some(a) => format!(
            "{}{}",
            openbabel::elements::symbol(a.atomic_number()),
            index + 1
        ),
        None => format!("#{}", index + 1),
    }
}

/// Check a geometry `generate_3d` reported as a success: OBBuilder can still
/// write NaN, runaway or coincident coordinates.
fn inspect_geometry(mol: &Molecule) -> Geometry {
    let coords = coordinates(mol);

    if coords.len() != mol.num_atoms() as usize {
        return Geometry::Unusable(
            "3D 構造の生成に失敗しました（座標を読み出せませんでした）。".to_string(),
        );
    }

    if !coords.iter().flatten().all(|v| v.is_finite()) {
        return Geometry::Unusable(
            "3D 構造の生成に失敗しました（座標が NaN になりました）。\
             原子の重なりや無理な結合がないか確認してください。"
                .to_string(),
        );
    }

    // OBBuilder sometimes flings an atom to an absurd coordinate (up to 1e243 Å)
    // and collapses the rest, which would otherwise read as merely cramped.
    const MAX_COORD: f64 = 1.0e4;
    if let Some(v) = coords
        .iter()
        .flatten()
        .find(|v| v.abs() > MAX_COORD)
        .copied()
    {
        return Geometry::Unusable(format!(
            "3D 構造の生成に失敗しました（原子が {v:.3e} Å に飛びました）。\
             もう一度お試しください。"
        ));
    }

    const COINCIDENT: f64 = 1e-3;
    // Bonded (and 1-3) atoms may be closer; failed builds put non-bonded pairs at
    // 0.5–1.1 Å.
    const MIN_NONBONDED: f64 = 1.2;

    let atoms: Vec<_> = mol.atoms().collect();
    let mut cramped: Option<String> = None;
    for i in 0..coords.len() {
        for j in (i + 1)..coords.len() {
            let (p, q) = (coords[i], coords[j]);
            let d2 = (p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2);
            if d2 >= MIN_NONBONDED * MIN_NONBONDED {
                continue;
            }
            let d = d2.sqrt();
            let msg = format!(
                "{} と {} が近すぎます: {:.3} Å。",
                atom_label(mol, i as u32),
                atom_label(mol, j as u32),
                d
            );

            if d < COINCIDENT {
                return Geometry::Unusable(format!(
                    "3D 構造の生成に失敗しました（{msg}）。\
                     水素は自動で付加されるため、番号は描いた原子より大きくなります。\
                     2D 構造を描き直すか、原子の配置を広げてみてください。"
                ));
            }
            let bonded = atoms[i].is_connected(&atoms[j]) || atoms[i].is_one_three(&atoms[j]);
            if !bonded {
                cramped.get_or_insert(msg);
            }
        }
    }

    match cramped {
        Some(msg) => Geometry::Cramped(msg),
        None => Geometry::Clean,
    }
}

/// The first pair of atoms drawn on the same point, as 1-based indices. The
/// editor has no fixed unit, so the threshold is relative to the drawn bonds.
fn coincident_atoms(src: &chembuider_rs::Molecule) -> Option<(usize, usize)> {
    let dist = |p: [f32; 2], q: [f32; 2]| ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2)).sqrt();

    let index_of = |id: u32| src.atoms.iter().position(|a| a.id == id);
    let mut lengths: Vec<f32> = src
        .bonds
        .iter()
        .filter_map(|b| Some((index_of(b.begin)?, index_of(b.end)?)))
        .map(|(i, j)| dist(src.atoms[i].pos, src.atoms[j].pos))
        .collect();
    if lengths.is_empty() {
        return None; // nothing bonded yet: no scale to judge against
    }
    // The median: the overlapping pair is usually bonded, so the minimum would
    // be the near-zero bond itself.
    lengths.sort_by(|a, b| a.total_cmp(b));
    let typical = lengths[lengths.len() / 2];
    if typical <= 0.0 {
        return None;
    }
    let limit = typical * 0.1;

    for i in 0..src.atoms.len() {
        for j in (i + 1)..src.atoms.len() {
            if dist(src.atoms[i].pos, src.atoms[j].pos) < limit {
                return Some((i + 1, j + 1));
            }
        }
    }
    None
}

/// All coordinates (Å) in one OpenBabel call when possible.
pub(crate) fn coordinates(mol: &Molecule) -> Vec<[f64; 3]> {
    mol.conformer_coordinates(0).unwrap_or_else(|| {
        mol.atoms()
            .map(|a| {
                let (x, y, z) = a.coords();
                [x, y, z]
            })
            .collect()
    })
}

/// Build the viewer molecule, which works in nm.
pub fn to_viewer_molecule(mol: &Molecule) -> moleucle_3dview_rs::Molecule {
    use lin_alg::f32::Vec3 as FVec3;
    use moleucle_3dview_rs::molecule::{Atom, Bond, Element};

    const ANGSTROM_TO_NM: f32 = 0.1;

    let coords = coordinates(mol);
    let atoms = mol
        .atoms()
        .enumerate()
        .map(|(i, a)| Atom {
            position: FVec3::new(
                coords[i][0] as f32 * ANGSTROM_TO_NM,
                coords[i][1] as f32 * ANGSTROM_TO_NM,
                coords[i][2] as f32 * ANGSTROM_TO_NM,
            ),
            element: Element::new(&openbabel::elements::symbol(a.atomic_number())),
            id: i,
            meta: None,
        })
        .collect();

    // `order` stays Kekulé (1–3) for aromatic rings, as the viewer needs.
    let bonds = mol
        .bonds()
        .map(|b| Bond {
            atom_a: b.begin_atom_index() as usize,
            atom_b: b.end_atom_index() as usize,
            order: b.order() as u8,
        })
        .collect();

    moleucle_3dview_rs::Molecule::from_atoms_bonds(atoms, bonds)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn atom(mol: &mut chembuider_rs::Molecule, el: &str, x: f32, y: f32, charge: i8) -> u32 {
        mol.add_atom(el.to_string(), [x, y], charge)
    }

    fn carbon(mol: &mut chembuider_rs::Molecule, x: f32, y: f32) -> u32 {
        atom(mol, "C", x, y, 0)
    }

    /// 5-benzylidenebarbituric acid: three carbonyls plus an exocyclic C=C on
    /// the ring carbon between two of them. This is the structure OpenBabel's
    /// builder fails on at random, so both the conversion test and the stress
    /// test above are built from it.
    fn benzylidene_barbituric_acid() -> chembuider_rs::Molecule {
        let mut m = chembuider_rs::Molecule::default();
        let c2 = carbon(&mut m, 0.0, 1.4);
        let n1 = atom(&mut m, "N", -1.21, 0.7, 0);
        let c6 = carbon(&mut m, -1.21, -0.7);
        let c5 = carbon(&mut m, 0.0, -1.4);
        let c4 = carbon(&mut m, 1.21, -0.7);
        let n3 = atom(&mut m, "N", 1.21, 0.7, 0);
        for (a, b) in [(c2, n1), (n1, c6), (c6, c5), (c5, c4), (c4, n3), (n3, c2)] {
            m.add_bond(a, b, BondOrder::Single);
        }
        for (c, x, y) in [(c2, 0.0, 2.8), (c6, -2.42, -1.4), (c4, 2.42, -1.4)] {
            let o = atom(&mut m, "O", x, y, 0);
            m.add_bond(c, o, BondOrder::Double);
        }
        let ch = carbon(&mut m, 0.0, -2.8);
        m.add_bond(c5, ch, BondOrder::Double);
        let ph: Vec<u32> = (0..6)
            .map(|i| {
                let a = std::f32::consts::FRAC_PI_3 * i as f32;
                carbon(&mut m, 1.21 + 1.4 * a.cos(), -3.5 - 1.4 * a.sin())
            })
            .collect();
        for i in 0..6 {
            let order = if i % 2 == 0 {
                BondOrder::Double
            } else {
                BondOrder::Single
            };
            m.add_bond(ph[i], ph[(i + 1) % 6], order);
        }
        m.add_bond(ch, ph[2], BondOrder::Single);
        m
    }

    /// 5-benzylidenebarbituric acid: three carbonyls plus an exocyclic C=C on the
    /// ring carbon between two of them. Grounds that this shape converts at all,
    /// so a report of "it won't go 3D" points at the drawing, not the chemistry.
    #[test]
    fn benzylidene_barbituric_acid_converts() {
        let _ob = crate::test_support::ob_guard();
        let m = benzylidene_barbituric_acid();
        // Repeatedly, because this is exactly the structure OpenBabel's builder
        // fails on at random — about one attempt in eight lands on overlapping
        // atoms or NaN coordinates. A single pass here would go green while the
        // app still failed for the user roughly every eighth press.
        //
        // The energy assertion is the load-bearing one. A cramped geometry is
        // handed on rather than refused, so "it converted" no longer says much;
        // what has to hold is that whatever comes back is something the rest of
        // the app can use, and a NaN energy is exactly what it cannot.
        for run in 0..20 {
            let converted = to_ob_molecule(&m, "UFF")
                .unwrap_or_else(|e| panic!("run {run}: benzylidene barbituric acid failed: {e}"));
            assert_eq!(converted.mol.formula(), "C11H8N2O3");
            assert!(
                converted.mol.energy("UFF").is_some_and(|e| e.is_finite()),
                "run {run}: a converted structure must have a real energy, not NaN"
            );
            if let Some(warning) = &converted.warning {
                assert!(
                    warning.contains("近すぎます"),
                    "run {run}: a warning must say what is wrong, got {warning:?}"
                );
            }
        }
    }

    /// Does asking the same topology for its energy over and over poison
    /// OpenBabel's shared force-field object? `OBForceField::Setup` takes a fast
    /// path when the molecule looks topologically identical to the last one, and
    /// a setup that failed leaves the shared instance marked invalid — which is
    /// exactly the shape of this crate's retry loop.
    /// `cargo test -- --ignored --nocapture forcefield_singleton_poisoning`
    #[test]
    #[ignore = "measurement"]
    fn forcefield_singleton_poisoning() {
        let _ob = crate::test_support::ob_guard();
        let m = benzylidene_barbituric_acid();
        let block = mol_block(&m);
        let mut line = String::new();
        let (mut none, mut total) = (0, 0);
        for _ in 0..60 {
            let mut mol = Molecule::parse(&block, "mol").expect("parse");
            mol.add_hydrogens();
            if !mol.generate_3d() {
                line.push('g');
                continue;
            }
            total += 1;
            match mol.energy("UFF") {
                None => {
                    none += 1;
                    line.push('N');
                }
                Some(e) if !e.is_finite() => line.push('!'),
                Some(e) if e.abs() > 1.0e5 => line.push('#'),
                Some(_) => line.push('.'),
            }
        }
        println!(
            "total={total} none={none}
{line}"
        );
    }

    /// Prints the distribution of single-point energies OBBuilder produces for
    /// the awkward structure below, so `ENERGY_CEILING` is chosen from data
    /// rather than guessed. Ignored: it is a measurement, not an assertion.
    /// `cargo test -- --ignored --nocapture press_energy_distribution`
    #[test]
    #[ignore = "measurement; prints the distribution ENERGY_CEILING is drawn from"]
    fn press_energy_distribution() {
        let _ob = crate::test_support::ob_guard();
        let m = benzylidene_barbituric_acid();
        let block = mol_block(&m);

        let mut energies: Vec<f64> = Vec::new();
        let mut nonfinite = 0;
        for _ in 0..300 {
            let mut mol = Molecule::parse(&block, "mol").expect("parse");
            mol.add_hydrogens();
            if !mol.generate_3d() {
                continue;
            }
            if matches!(inspect_geometry(&mol), Geometry::Unusable(_)) {
                continue;
            }
            match mol.energy("UFF") {
                Some(e) if e.is_finite() => energies.push(e.abs()),
                _ => nonfinite += 1,
            }
        }
        energies.sort_by(f64::total_cmp);
        let at = |q: f64| energies[((energies.len() - 1) as f64 * q) as usize];
        println!(
            "n={} nonfinite={nonfinite} min={:.3e} p50={:.3e} p90={:.3e} p99={:.3e} max={:.3e}",
            energies.len(),
            energies[0],
            at(0.50),
            at(0.90),
            at(0.99),
            energies[energies.len() - 1],
        );
    }

    /// How often pressing "→ 3D 生成" gives back something with an absurd
    /// energy, measured rather than argued about.
    ///
    /// Ignored because it is a statistical check over 400 builds, not a unit
    /// test: run it with `cargo test -- --ignored --nocapture bad_press_rate`
    /// after touching `inspect_geometry`. The number it prints is the one the
    /// user experiences as "何回か押していると NaN になる"; before the coordinate
    /// bound and the non-bonded threshold it sat at roughly one press in
    /// seventy.
    #[test]
    #[ignore = "statistical; run explicitly after changing inspect_geometry"]
    fn bad_press_rate() {
        let _ob = crate::test_support::ob_guard();
        let m = benzylidene_barbituric_acid();

        const PRESSES: usize = 400;
        let (mut refused, mut warned, mut absurd, mut worst) = (0, 0, 0, 0.0f64);
        for _ in 0..PRESSES {
            match to_ob_molecule(&m, "UFF") {
                Err(_) => refused += 1,
                Ok(c) => {
                    if c.warning.is_some() {
                        warned += 1;
                    }
                    let e = c.mol.energy("UFF").unwrap_or(f64::NAN);
                    if !e.is_finite() || e.abs() > 1.0e6 {
                        absurd += 1;
                    }
                    if e.is_finite() && e.abs() > worst {
                        worst = e.abs();
                    }
                }
            }
        }
        println!(
            "presses {PRESSES}: refused {refused}, warned {warned}, \
             absurd energy {absurd}, worst |E| {worst:.3e}"
        );
        assert_eq!(absurd, 0, "a press must never hand back an absurd energy");
    }

    /// The failure that made pressing "→ 3D 生成" repeatedly produce a NaN
    /// energy: OBBuilder sometimes flings one atom to a finite but astronomical
    /// coordinate and lets the rest collapse together. Judged on separation
    /// alone that reads as a merely tight contact and gets handed on, and the
    /// force field then returns `inf`. The coordinate bound is what names it.
    #[test]
    fn a_runaway_coordinate_is_unusable() {
        let _ob = crate::test_support::ob_guard();
        let mut mol = Molecule::parse("CCO", "smi").expect("parse");
        assert!(mol.generate_3d(), "gen3d");
        assert!(
            matches!(inspect_geometry(&mol), Geometry::Clean),
            "a freshly built ethanol should be clean"
        );

        let mut coords = coordinates(&mol);
        coords[0][0] = 1.0e208;
        assert!(
            mol.set_coordinates(&crate::geom3d::flatten(&coords)),
            "write"
        );

        match inspect_geometry(&mol) {
            Geometry::Unusable(msg) => assert!(msg.contains("飛びました"), "{msg}"),
            _ => panic!("an atom at 1e208 Å must not be handed on"),
        }
    }

    /// Bonded atoms are legitimately closer than the non-bonded threshold — a
    /// C–H bond is about 1.09 Å — so a check that did not consult the topology
    /// would call every ordinary structure cramped and warn on all of them.
    #[test]
    fn ordinary_bonds_are_not_mistaken_for_close_contacts() {
        let _ob = crate::test_support::ob_guard();
        for smiles in ["CCO", "c1ccccc1", "CC(=O)N"] {
            let mut mol = Molecule::parse(smiles, "smi").expect("parse");
            assert!(mol.generate_3d(), "gen3d {smiles}");
            assert!(
                matches!(inspect_geometry(&mol), Geometry::Clean),
                "{smiles} should be clean, its shortest bond is about 1.09 Å"
            );
        }
    }

    /// Two atoms on the same spot drive OpenBabel's builder to NaN coordinates
    /// while `generate_3d` still returns true, so the structure silently reaches
    /// the viewer as nothing at all. Both guards exist to stop that.
    #[test]
    fn overlapping_atoms_are_rejected_not_silently_nan() {
        let _ob = crate::test_support::ob_guard();
        let mut m = chembuider_rs::Molecule::default();
        let a = carbon(&mut m, 0.0, 0.0);
        let b = carbon(&mut m, 1.4, 0.0);
        m.add_bond(a, b, BondOrder::Single);
        // A third carbon all but on top of `b` — a double-click in the editor.
        let c = carbon(&mut m, 1.4 + 0.001, 0.0);
        m.add_bond(b, c, BondOrder::Single);

        let err = to_ob_molecule(&m, "UFF")
            .err()
            .expect("overlapping atoms must be reported");
        assert!(err.contains("同じ位置"), "unhelpful message: {err}");
    }

    #[test]
    fn methane_gets_four_hydrogens() {
        let _ob = crate::test_support::ob_guard();
        let mut mol = chembuider_rs::Molecule::default();
        carbon(&mut mol, 0.0, 0.0);
        let ob = to_ob_molecule(&mol, "UFF").expect("build").mol;
        assert_eq!(ob.formula(), "CH4");
        assert_eq!(ob.num_atoms(), 5, "C + 4H");
    }

    #[test]
    fn ethene_double_bond_leaves_two_h_per_carbon() {
        let _ob = crate::test_support::ob_guard();
        let mut mol = chembuider_rs::Molecule::default();
        let a = carbon(&mut mol, 0.0, 0.0);
        let b = carbon(&mut mol, 1.4, 0.0);
        mol.add_bond(a, b, BondOrder::Double);
        let ob = to_ob_molecule(&mol, "UFF").expect("build").mol;
        assert_eq!(ob.formula(), "C2H4", "sp2 C contributes 2 H each");
    }

    #[test]
    fn generated_structure_is_3d() {
        let _ob = crate::test_support::ob_guard();
        let mut mol = chembuider_rs::Molecule::default();
        let a = carbon(&mut mol, 0.0, 0.0);
        let b = carbon(&mut mol, 1.4, 0.0);
        mol.add_bond(a, b, BondOrder::Single);
        let ob = to_ob_molecule(&mol, "UFF").expect("build").mol;
        assert_eq!(ob.dimension(), 3);
        assert!(
            coordinates(&ob).iter().any(|p| p[2].abs() > 1e-6),
            "expected non-zero z somewhere"
        );
    }

    /// The editor has always carried a formal charge; before OpenBabel it was
    /// dropped on the way to 3D.
    #[test]
    fn formal_charge_reaches_openbabel() {
        let _ob = crate::test_support::ob_guard();
        let mut mol = chembuider_rs::Molecule::default();
        atom(&mut mol, "N", 0.0, 0.0, 1);
        let ob = to_ob_molecule(&mol, "UFF").expect("build").mol;
        assert_eq!(ob.total_charge(), 1);
        assert_eq!(ob.formula(), "H4N+", "ammonium takes four hydrogens");
    }

    #[test]
    fn unknown_element_is_rejected() {
        let _ob = crate::test_support::ob_guard();
        let mut mol = chembuider_rs::Molecule::default();
        atom(&mut mol, "Xx", 0.0, 0.0, 0);
        assert!(to_ob_molecule(&mol, "UFF").is_err());
    }

    #[test]
    fn empty_structure_is_rejected() {
        let _ob = crate::test_support::ob_guard();
        let mol = chembuider_rs::Molecule::default();
        assert!(to_ob_molecule(&mol, "UFF").is_err());
    }

    /// Benzene drawn as an alternating ring: OpenBabel perceives the aromaticity
    /// the old exporter never did (which is what earns `C.ar` in MOL2), while
    /// `order` stays Kekulé so the viewer can draw it.
    #[test]
    fn benzene_is_perceived_aromatic_and_reaches_the_viewer() {
        let _ob = crate::test_support::ob_guard();
        let mut ring = chembuider_rs::Molecule::default();
        let ids: Vec<u32> = (0..6)
            .map(|i| {
                let angle = std::f32::consts::FRAC_PI_3 * i as f32;
                carbon(&mut ring, 1.4 * angle.cos(), 1.4 * angle.sin())
            })
            .collect();
        for i in 0..6 {
            let order = if i % 2 == 0 {
                BondOrder::Double
            } else {
                BondOrder::Single
            };
            ring.add_bond(ids[i], ids[(i + 1) % 6], order);
        }

        let ob = to_ob_molecule(&ring, "UFF").expect("build").mol;
        assert_eq!(ob.formula(), "C6H6");
        assert_eq!(
            ob.bonds().filter(|b| b.is_aromatic()).count(),
            6,
            "the whole ring should come back aromatic"
        );

        let view = to_viewer_molecule(&ob);
        assert_eq!(view.atoms.len(), 12);
        assert!(
            view.bonds.iter().all(|b| (1..=3).contains(&b.order)),
            "the viewer draws `order` parallel lines, so it must stay Kekulé"
        );
        assert!(
            view.atoms.iter().any(|a| a.position.x.abs() > 1e-6),
            "expected real coordinates, not an all-zero geometry"
        );
        // Benzene spans ~3 Å, so in nm every atom sits well inside 1.0.
        assert!(
            view.atoms.iter().all(|a| a.position.x.abs() < 1.0),
            "positions should be nm, not Å"
        );
    }
}
