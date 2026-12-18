//! Selection state and side panel for editing the 3D structure. The panel only
//! returns an [`Action`]; `main.rs` carries it out.

use crate::constraints::{Constraint, Kind};
use crate::dihedral::Selection;
use crate::ik::Goal;
use crate::theme::{self, PAL};
use crate::viewport3d::Hit;
use egui::RichText;
use moleucle_3dview_rs::{AtomGroup, AtomGroupState, AtomPairState};

/// Most atoms any consumer of `picked` needs (a dihedral restraint).
const MAX_PICKED: usize = 4;

/// Degrees per wheel notch: plain, Shift, Ctrl.
pub const STEP_DEGREES: f64 = 5.0;
pub const STEP_FINE_DEGREES: f64 = 1.0;
pub const STEP_COARSE_DEGREES: f64 = 15.0;

const UNDO_DEPTH: usize = 20;

const ANCHOR_COLOR: (f32, f32, f32) = (0.98, 0.66, 0.15);
const BOND_COLOR: (f32, f32, f32) = (0.20, 0.75, 0.95);
const IK_COLOR: (f32, f32, f32) = (0.85, 0.30, 0.80);
/// Pale: it can cover most of the structure.
const MOVING_COLOR: (f32, f32, f32) = (0.45, 0.55, 0.70);

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Action {
    /// Turn the selected bond by this many degrees.
    Rotate(f64),
    /// Set the selected bond's torsion to this absolute angle, in degrees.
    SetAngle(f64),
    Solve(Goal),
    Undo,
}

/// The selected goal, kept apart from [`Goal`] so the typed distance survives.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum GoalKind {
    #[default]
    Distance,
    Far,
    Near,
}

/// Molecule readings the panel shows, gathered by `main.rs`.
#[derive(Clone, Debug, Default)]
pub struct Readout {
    pub torsion_degrees: Option<f64>,
    /// Why the selected bond cannot be turned.
    pub rotation_error: Option<&'static str>,
    pub pair_distance: Option<f64>,
    /// What a restraint of the current kind would measure over the picked atoms.
    pub pending_constraint: Option<f64>,
    /// Current value of each of `Edit3d::constraints`.
    pub constraint_values: Vec<f64>,
}

#[derive(Default)]
pub struct Edit3d {
    pub selection: Selection,
    /// Endpoints of `selection.bond`, resolved by `main.rs`.
    bond_atoms: Option<(u32, u32)>,
    /// Atoms a turn of the wheel would move, resolved by `main.rs`.
    moving: Vec<u32>,
    /// Atoms picked in the viewport, oldest first; clicking toggles.
    pub picked: Vec<u32>,
    /// Restraints for the next minimization.
    pub constraints: Vec<Constraint>,
    pub constraint_kind: Kind,
    constraint_target: f64,
    /// The kind and atoms `constraint_target` was seeded for. Seeding once per
    /// selection, not per frame, keeps the box typeable (`DragValue` in text
    /// mode does not report focus).
    constraint_seeded_for: Option<(Kind, Vec<u32>)>,
    pub goal_kind: GoalKind,
    pub target_distance: f64,
    /// Result of the last solve.
    pub report: Option<String>,
    /// Geometry before each edit, newest last.
    undo: Vec<Vec<[f64; 3]>>,
    /// Absolute-angle box; follows the molecule unless `angle_active`.
    angle_input: f64,
    angle_active: bool,
}

impl Edit3d {
    pub fn new() -> Self {
        Self {
            target_distance: 4.0,
            ..Default::default()
        }
    }

    /// Drop everything tied to the current molecule, keeping the solver goal.
    pub fn reset(&mut self) {
        let (target, goal) = (self.target_distance, self.goal_kind);
        *self = Self::new();
        self.target_distance = target;
        self.goal_kind = goal;
    }

    pub fn set_resolved(&mut self, bond_atoms: Option<(u32, u32)>, moving: Vec<u32>) {
        self.bond_atoms = bond_atoms;
        self.moving = moving;
    }

    /// The newest two picked atoms, which the solver acts on.
    pub fn ik_pair(&self) -> Option<[u32; 2]> {
        match self.picked[..] {
            [.., a, b] => Some([a, b]),
            _ => None,
        }
    }

    /// The newest `kind.arity()` picked atoms, in pick order.
    pub fn constraint_atoms(&self, kind: Kind) -> Option<&[u32]> {
        let n = kind.arity();
        (self.picked.len() >= n).then(|| &self.picked[self.picked.len() - n..])
    }

    /// A left click: an atom toggles in `picked`, a bond becomes the rotation
    /// axis, empty space clears both.
    pub fn on_primary(&mut self, hit: Hit) {
        match hit {
            Hit::Atom(i) => {
                let i = i as u32;
                match self.picked.iter().position(|&x| x == i) {
                    Some(pos) => {
                        self.picked.remove(pos);
                    }
                    None => {
                        self.picked.push(i);
                        if self.picked.len() > MAX_PICKED {
                            self.picked.remove(0);
                        }
                    }
                }
                self.report = None;
            }
            Hit::Bond(i) => self.selection.bond = Some(i as u32),
            Hit::Nothing => {
                self.selection.bond = None;
                self.bond_atoms = None;
                self.moving.clear();
                self.picked.clear();
            }
        }
    }

    /// A right click: an atom becomes the anchor, empty space clears it.
    pub fn on_secondary(&mut self, hit: Hit) {
        match hit {
            Hit::Atom(i) => self.selection.anchor = Some(i as u32),
            Hit::Bond(_) => {}
            Hit::Nothing => self.selection.anchor = None,
        }
    }

    /// Degrees to turn for `lines` of wheel travel, or `None` when nothing is
    /// armed or the wheel did not move.
    pub fn wheel_degrees(&self, lines: f32, modifiers: egui::Modifiers) -> Option<f64> {
        if lines.abs() <= f32::EPSILON || !self.selection.is_armed() {
            return None;
        }
        let step = if modifiers.shift {
            STEP_FINE_DEGREES
        } else if modifiers.command {
            STEP_COARSE_DEGREES
        } else {
            STEP_DEGREES
        };
        Some(step * lines as f64)
    }

    pub fn push_undo(&mut self, coords: Vec<[f64; 3]>) {
        if self.undo.len() == UNDO_DEPTH {
            self.undo.remove(0);
        }
        self.undo.push(coords);
    }

    pub fn pop_undo(&mut self) -> Option<Vec<[f64; 3]>> {
        self.undo.pop()
    }

    /// Forget the history but keep the selection.
    pub fn clear_undo(&mut self) {
        self.undo.clear();
    }

    pub fn goal(&self) -> Goal {
        match self.goal_kind {
            GoalKind::Distance => Goal::Distance(self.target_distance),
            GoalKind::Far => Goal::AsFarAsPossible,
            GoalKind::Near => Goal::AsCloseAsPossible,
        }
    }

    /// Highlight overlays for the selection. Each atom goes into only the first
    /// group that claims it, so spheres do not stack.
    pub fn overlays(&self) -> (AtomGroupState, AtomPairState) {
        let mut used: Vec<usize> = Vec::new();
        let mut groups: Vec<AtomGroup> = Vec::new();

        let mut add = |indices: &[u32], color: (f32, f32, f32)| {
            let mut fresh = Vec::new();
            for &i in indices {
                let i = i as usize;
                if !used.contains(&i) {
                    used.push(i);
                    fresh.push(i);
                }
            }
            if !fresh.is_empty() {
                groups.push(AtomGroup {
                    atom_indices: fresh,
                    color,
                });
            }
        };

        if let Some(anchor) = self.selection.anchor {
            add(&[anchor], ANCHOR_COLOR);
        }
        add(&self.picked, IK_COLOR);

        let pairs = match self.bond_atoms {
            Some((a, b)) if self.selection.bond.is_some() => {
                add(&[a, b], BOND_COLOR);
                vec![(a as usize, b as usize)]
            }
            _ => Vec::new(),
        };
        add(&self.moving, MOVING_COLOR);

        (
            AtomGroupState {
                groups,
                visible: true,
                opacity: 0.55,
            },
            AtomPairState::new(pairs),
        )
    }
}

/// Draw the panel. `label_of` turns an atom index into something like `C3`.
pub fn panel(
    ui: &mut egui::Ui,
    edit: &mut Edit3d,
    readout: Readout,
    label_of: &dyn Fn(u32) -> String,
    enabled: bool,
) -> Option<Action> {
    let mut action = None;

    ui.add_enabled_ui(enabled, |ui| {
        ui.add_space(4.0);
        theme::group_label(ui, "3D 編集");
        ui.add_space(6.0);

        // ── selection ──
        row(ui, "アンカー", edit.selection.anchor.map(label_of));
        row(
            ui,
            "結合",
            edit.bond_atoms
                .filter(|_| edit.selection.bond.is_some())
                .map(|(a, b)| format!("{} – {}", label_of(a), label_of(b))),
        );
        row(
            ui,
            "対象原子",
            (!edit.picked.is_empty()).then(|| {
                edit.picked
                    .iter()
                    .map(|&i| label_of(i))
                    .collect::<Vec<_>>()
                    .join(" , ")
            }),
        );
        if ui.button("選択を解除").clicked() {
            edit.selection.clear();
            edit.bond_atoms = None;
            edit.moving.clear();
            edit.picked.clear();
            edit.report = None;
        }

        ui.add_space(10.0);
        ui.separator();
        ui.add_space(6.0);

        // ── dihedral ──
        ui.label(RichText::new("二面角").size(12.0).color(PAL.label));
        match readout.torsion_degrees {
            Some(current) => {
                if !edit.angle_active {
                    edit.angle_input = current;
                }
                let dv = ui.add(
                    egui::DragValue::new(&mut edit.angle_input)
                        .speed(1.0)
                        .range(-180.0..=180.0)
                        .suffix("°"),
                );
                edit.angle_active = dv.has_focus() || dv.dragged();
                if dv.changed() {
                    action = Some(Action::SetAngle(edit.angle_input));
                }
                ui.label(
                    RichText::new(
                        "ビュー上でホイールを回すと、アンカー側を固定したまま反対側が回ります（Shift で細かく、Ctrl で粗く）。",
                    )
                    .size(11.0)
                    .color(PAL.label),
                );
            }
            None => {
                edit.angle_active = false;
                match readout.rotation_error {
                    Some(reason) => {
                        ui.label(RichText::new(reason).size(11.0).color(PAL.danger_text));
                    }
                    None => {
                        ui.label(
                            RichText::new(
                                "原子を右クリックしてアンカーに、結合を左クリックして回転軸にします。",
                            )
                            .size(11.0)
                            .color(PAL.label),
                        );
                    }
                }
            }
        }

        ui.add_space(10.0);
        ui.separator();
        ui.add_space(6.0);

        // ── inverse kinematics ──
        ui.label(
            RichText::new("逆運動学（2原子の距離）")
                .size(12.0)
                .color(PAL.label),
        );
        row(
            ui,
            "現在",
            readout.pair_distance.map(|d| format!("{d:.3} Å")),
        );

        ui.radio_value(&mut edit.goal_kind, GoalKind::Distance, "距離を指定");
        ui.horizontal(|ui| {
            ui.add_space(20.0);
            ui.add_enabled(
                edit.goal_kind == GoalKind::Distance,
                egui::DragValue::new(&mut edit.target_distance)
                    .speed(0.05)
                    .range(0.5..=100.0)
                    .suffix(" Å"),
            );
        });
        ui.radio_value(&mut edit.goal_kind, GoalKind::Far, "できるだけ遠く");
        ui.radio_value(&mut edit.goal_kind, GoalKind::Near, "できるだけ近く");

        ui.add_space(6.0);
        if ui
            .add_enabled(edit.ik_pair().is_some(), egui::Button::new("解く"))
            .on_disabled_hover_text("3D ビューで原子を2つ左クリックしてください。")
            .clicked()
        {
            action = Some(Action::Solve(edit.goal()));
        }

        if let Some(report) = &edit.report {
            ui.add_space(4.0);
            ui.label(RichText::new(report).size(11.0));
        }

        ui.add_space(10.0);
        ui.separator();
        ui.add_space(6.0);

        // ── MM constraints ──
        ui.label(
            RichText::new("MM 制約")
                .size(12.0)
                .color(PAL.label),
        );
        ui.horizontal(|ui| {
            for &kind in Kind::ALL {
                ui.radio_value(&mut edit.constraint_kind, kind, kind.label());
            }
        });

        let kind = edit.constraint_kind;
        let picked: Option<Vec<u32>> = edit.constraint_atoms(kind).map(|a| a.to_vec());
        row(
            ui,
            "対象",
            picked.as_ref().map(|a| {
                a.iter()
                    .map(|&i| label_of(i))
                    .collect::<Vec<_>>()
                    .join(" – ")
            }),
        );
        row(
            ui,
            "現在",
            readout
                .pending_constraint
                .map(|v| format!("{v:.3} {}", kind.unit())),
        );

        match (&picked, readout.pending_constraint) {
            (Some(atoms), Some(current)) => {
                let key = (kind, atoms.clone());
                if edit.constraint_seeded_for.as_ref() != Some(&key) {
                    edit.constraint_target = current;
                    edit.constraint_seeded_for = Some(key);
                }
                ui.horizontal(|ui| {
                    ui.label(RichText::new("目標").size(11.0).color(PAL.label));
                    ui.add(
                        egui::DragValue::new(&mut edit.constraint_target)
                            .speed(if kind == Kind::Distance { 0.02 } else { 1.0 })
                            .range(kind.range())
                            .suffix(format!(" {}", kind.unit())),
                    );
                });

                ui.horizontal_wrapped(|ui| {
                    if ui
                        .small_button("現在値")
                        .on_hover_text(format!("{current:.3} {}", kind.unit()))
                        .clicked()
                    {
                        edit.constraint_target = current;
                    }
                    for (name, value) in kind.presets() {
                        if ui
                            .small_button(*name)
                            .on_hover_text(format!("{value} {}", kind.unit()))
                            .clicked()
                        {
                            edit.constraint_target = *value;
                        }
                    }
                });

                ui.add_space(4.0);
                if ui.button("＋ 制約を追加").clicked()
                    && let Some(c) = Constraint::new(kind, atoms, edit.constraint_target)
                {
                    edit.constraints.push(c);
                }
            }
            _ => {
                edit.constraint_seeded_for = None;
                ui.label(
                    RichText::new(format!(
                        "3D ビューで原子を{}つ左クリックしてください。",
                        kind.arity()
                    ))
                    .size(11.0)
                    .color(PAL.label),
                );
            }
        }

        if !edit.constraints.is_empty() {
            ui.add_space(6.0);
            let mut remove = None;
            for (i, c) in edit.constraints.iter_mut().enumerate() {
                ui.horizontal(|ui| {
                    if ui
                        .small_button("×")
                        .on_hover_text("この制約を削除")
                        .clicked()
                    {
                        remove = Some(i);
                    }
                    let kind = c.kind();
                    let atoms = c
                        .atoms()
                        .iter()
                        .map(|&a| label_of(a))
                        .collect::<Vec<_>>()
                        .join("–");
                    ui.label(RichText::new(atoms).size(11.0));

                    let mut target = c.target();
                    if ui
                        .add(
                            egui::DragValue::new(&mut target)
                                .speed(if kind == Kind::Distance { 0.02 } else { 1.0 })
                                .range(kind.range())
                                .suffix(format!(" {}", kind.unit())),
                        )
                        .changed()
                    {
                        c.set_target(target);
                    }

                    if let Some(v) = readout.constraint_values.get(i) {
                        ui.label(
                            RichText::new(format!("現在 {v:.2}"))
                                .size(11.0)
                                .color(PAL.label),
                        );
                    }
                });
            }
            if let Some(i) = remove {
                edit.constraints.remove(i);
            }
            match crate::constraints::conflict(&edit.constraints) {
                Some(message) => {
                    ui.label(RichText::new(message).size(11.0).color(PAL.danger_text));
                }
                None => {
                    ui.label(
                        RichText::new("「▶ MM 最小化」を実行すると、これらを保ったまま最適化します。")
                            .size(11.0)
                            .color(PAL.label),
                    );
                }
            }
        }

        ui.add_space(10.0);
        ui.separator();
        ui.add_space(6.0);

        if ui
            .add_enabled(!edit.undo.is_empty(), egui::Button::new("↶ 3D 編集を取り消す"))
            .clicked()
        {
            action = Some(Action::Undo);
        }
    });

    action
}

/// One `label   value` line, with an em dash where there is nothing selected.
fn row(ui: &mut egui::Ui, label: &str, value: Option<String>) {
    ui.horizontal(|ui| {
        ui.label(RichText::new(label).size(12.0).color(PAL.label));
        ui.label(RichText::new(value.unwrap_or_else(|| "—".to_string())).size(12.0));
    });
}
