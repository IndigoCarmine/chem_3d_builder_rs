//! Selectable force fields, mapped to OpenBabel's force-field plugin ids.

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum FfKind {
    #[default]
    Uff,
    Mmff94,
    Mmff94s,
    Gaff,
    Ghemical,
}

impl FfKind {
    pub const ALL: [FfKind; 5] = [
        FfKind::Uff,
        FfKind::Mmff94,
        FfKind::Mmff94s,
        FfKind::Gaff,
        FfKind::Ghemical,
    ];

    /// OpenBabel's plugin id, also shown in the UI. There is no MM2: OpenBabel
    /// 3.2.1 does not build it.
    pub fn ob_id(&self) -> &'static str {
        match self {
            FfKind::Uff => "UFF",
            FfKind::Mmff94 => "MMFF94",
            FfKind::Mmff94s => "MMFF94s",
            FfKind::Gaff => "GAFF",
            FfKind::Ghemical => "Ghemical",
        }
    }

    /// Hardcoded because asking OpenBabel takes its global lock, too costly per
    /// frame; a test checks these against OpenBabel.
    pub fn energy_unit(&self) -> &'static str {
        match self {
            FfKind::Mmff94 | FfKind::Mmff94s => "kcal/mol",
            FfKind::Uff | FfKind::Gaff | FfKind::Ghemical => "kJ/mol",
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_id_resolves_and_unit_matches_openbabel() {
        let _ob = crate::test_support::ob_guard();
        for k in FfKind::ALL {
            assert_eq!(
                openbabel::forcefield_energy_unit(k.ob_id()).as_deref(),
                Some(k.energy_unit()),
                "{} reports a different unit than we label it with",
                k.ob_id()
            );
        }
    }

    #[test]
    fn mm2_is_not_available() {
        let _ob = crate::test_support::ob_guard();
        assert_eq!(openbabel::forcefield_energy_unit("MM2"), None);
    }
}
