//! A copy of `moleucle_3dview_rs::InteractiveMoleculeViewport::show` (0.11.0)
//! whose input handling also reports bond clicks, right-clicks and the wheel,
//! which the upstream widget swallows. Keep the rest identical to upstream; the
//! deliberate differences are marked `DIFFERS`.

use eframe::egui::{self, PointerButton, Sense};
use lin_alg::f32::Vec3;
use moleucle_3dview_rs::{
    AtomGroupRender, AtomPairRender, Molecule, MoleculeViewer, OffscreenRenderer, RenderFrameState,
    RenderStyle, SharedRenderStates,
    camera::{Camera, OrbitalCamera},
    new_shared_states, set_state_by_type,
    viewer::ViewerEvent,
};

/// What a ray through the pointer hit.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Hit {
    Atom(usize),
    Bond(usize),
    Nothing,
}

/// What the user did to the 3D view this frame.
#[derive(Clone, Copy, Debug, Default)]
pub struct Frame3dResponse {
    pub primary: Option<Hit>,
    /// A right-click; never fires on a right-drag (pan).
    pub secondary: Option<Hit>,
    /// Wheel travel in lines (notches); non-zero only with `capture_scroll`.
    pub scroll_lines: f32,
}

pub struct Viewport3d {
    viewer: MoleculeViewer,
    camera: OrbitalCamera,
    offscreen: OffscreenRenderer,
    shared_states: SharedRenderStates,
    /// Size of the last rendered frame, for `read_rgba` to label its output.
    last_size: (u32, u32),
}

impl Viewport3d {
    pub fn new() -> Self {
        let mut offscreen = OffscreenRenderer::new();
        offscreen.add_additional_render(Box::new(AtomGroupRender::new()));
        offscreen.add_additional_render(Box::new(AtomPairRender::new()));
        // Bonds have to be visible to be clicked.
        offscreen.set_render_style(RenderStyle::BallStick);

        Self {
            viewer: MoleculeViewer::new(),
            camera: OrbitalCamera::default(),
            offscreen,
            shared_states: new_shared_states(),
            last_size: (1, 1),
        }
    }

    pub fn set_molecule(&mut self, molecule: Molecule) {
        self.viewer.set_molecule(molecule);
    }

    pub fn has_molecule(&self) -> bool {
        self.viewer.molecule.is_some()
    }

    /// Update atom positions in place from Ångström coordinates.
    pub fn update_positions_angstrom(&mut self, coords: &[[f32; 3]]) -> Result<(), String> {
        self.viewer.update_positions_angstrom(coords)
    }

    pub fn focus_on_molecule_center(&mut self) {
        if let Some(molecule) = self.viewer.molecule.as_ref() {
            self.camera.center = molecule.center();
            self.camera.radius = molecule.radius() * 2.0;
        }
    }

    /// Publish an overlay's state to the renderer.
    pub fn set_state_by_type<T: 'static + Send + Sync>(&mut self, state: T) {
        set_state_by_type(&self.shared_states, state);
    }

    pub fn render_style(&self) -> RenderStyle {
        self.offscreen.render_style()
    }

    pub fn set_render_style(&mut self, render_style: RenderStyle) {
        self.offscreen.set_render_style(render_style);
    }

    pub fn free_egui_texture(&mut self, render_state: &egui_wgpu::RenderState) {
        self.offscreen.free_egui_texture(render_state);
    }

    /// The last rendered frame as `(width, height, rgba)`. Blocks on the GPU
    /// copy, so this is for an explicit export, not per frame.
    pub fn read_rgba(
        &self,
        render_state: &egui_wgpu::RenderState,
    ) -> Result<(u32, u32, Vec<u8>), String> {
        let rgba = self.offscreen.read_rgba(render_state)?;
        Ok((self.last_size.0, self.last_size.1, rgba))
    }

    pub fn show(
        &mut self,
        ui: &mut egui::Ui,
        render_state: &egui_wgpu::RenderState,
        capture_scroll: bool,
    ) -> Result<Frame3dResponse, String> {
        let available = ui.available_size_before_wrap();
        let width = available.x.max(1.0) as u32;
        let height = available.y.max(1.0) as u32;
        self.camera.set_aspect(width as f32 / height as f32);
        self.last_size = (width, height);

        if let Some(molecule) = self.viewer.molecule.as_ref() {
            let distance = (self.camera.position() - molecule.center()).magnitude();
            self.offscreen.submit_lod_distance(distance);
        }

        self.offscreen
            .ensure_resources(render_state, width, height)?;

        let view_proj = self.camera.view_projection().data;
        let cam_rot = self.camera.camera_rotation();
        let camera_right = cam_rot.rotate_vec(Vec3::new(1.0, 0.0, 0.0));
        let camera_up = cam_rot.rotate_vec(Vec3::new(0.0, 1.0, 0.0));
        let camera_forward = cam_rot.rotate_vec(Vec3::new(0.0, 0.0, 1.0));

        let frame = RenderFrameState::new(
            self.viewer.molecule.as_ref(),
            view_proj,
            Some(self.camera.position()),
            self.camera.fov_y(),
            camera_right,
            camera_up,
            camera_forward,
            self.viewer.color_fn,
            Some(&self.shared_states),
            self.offscreen.render_style(),
            self.offscreen.mesh_resolution(),
            self.offscreen.is_low_mode(),
            self.viewer.molecule_opacity,
        )
        .with_geometry_revision(self.viewer.revision())
        .with_visible_atoms(self.viewer.visible_atoms())
        .with_periodic_images(self.viewer.periodic_images())
        .with_atom_attrs(
            self.viewer.atom_radii.as_deref(),
            self.viewer.atom_colors.as_deref(),
        );

        self.offscreen
            .render_frame_with_state(render_state, &frame)?;

        let texture_id = self
            .offscreen
            .texture_id()
            .ok_or_else(|| "No texture id registered".to_string())?;

        let response = ui.add(
            egui::Image::from_texture(egui::load::SizedTexture::new(
                texture_id,
                egui::vec2(width as f32, height as f32),
            ))
            .sense(Sense::click_and_drag()),
        );

        let ctx = ui.ctx().clone();
        Ok(self.handle_interaction(&ctx, &response, capture_scroll))
    }

    /// Ray-pick at a pointer position local to `rect`.
    fn pick_at(&self, pointer: egui::Pos2, rect: egui::Rect) -> Hit {
        let local = pointer - rect.min;
        let (origin, dir) = self.camera.ray_from_screen(
            local.x,
            local.y,
            rect.width().max(1.0),
            rect.height().max(1.0),
        );
        match self.viewer.pick(origin, dir) {
            // DIFFERS (1/3): upstream drops the bond hit.
            Some(ViewerEvent::AtomClicked(i)) => Hit::Atom(i),
            Some(ViewerEvent::BondClicked(i)) => Hit::Bond(i),
            _ => Hit::Nothing,
        }
    }

    fn handle_interaction(
        &mut self,
        ctx: &egui::Context,
        response: &egui::Response,
        capture_scroll: bool,
    ) -> Frame3dResponse {
        let mut out = Frame3dResponse::default();

        // DIFFERS (2/3): the host can claim the wheel. It gets raw events, not
        // `smooth_scroll_delta`, whose eased tail is lost once the app sleeps.
        if response.hovered() {
            if capture_scroll {
                out.scroll_lines = wheel_lines(ctx);
            } else {
                let scroll = ctx.input(|i| i.smooth_scroll_delta.y);
                if scroll.abs() > f32::EPSILON {
                    self.camera.dolly(scroll * 0.02);
                }
            }
        }

        // Primary drag: orbit (Shift+drag or middle/right drag: pan)
        if response.dragged_by(PointerButton::Primary) {
            let delta = response.drag_delta();
            if ctx.input(|i| i.modifiers.shift) {
                self.camera
                    .pan(lin_alg::f32::Vec2::new(delta.x * 0.01, delta.y * 0.01));
            } else {
                self.camera.orbit(delta.x * 0.005, delta.y * 0.005);
            }
        }

        if response.dragged_by(PointerButton::Secondary)
            || response.dragged_by(PointerButton::Middle)
        {
            let delta = response.drag_delta();
            self.camera
                .pan(lin_alg::f32::Vec2::new(delta.x * 0.01, delta.y * 0.01));
        }

        if response.clicked_by(PointerButton::Primary)
            && let Some(pointer) = response.interact_pointer_pos()
        {
            out.primary = Some(self.pick_at(pointer, response.rect));
        }

        // DIFFERS (3/3): upstream has no secondary click.
        if response.clicked_by(PointerButton::Secondary)
            && let Some(pointer) = response.interact_pointer_pos()
        {
            out.secondary = Some(self.pick_at(pointer, response.rect));
        }

        out
    }
}

/// This frame's unsmoothed wheel travel, in lines; trackpad points are
/// converted with egui's own points-per-line.
fn wheel_lines(ctx: &egui::Context) -> f32 {
    let points_per_line = ctx
        .options(|o| o.input_options.line_scroll_speed)
        .max(f32::EPSILON);
    ctx.input(|i| {
        i.raw
            .events
            .iter()
            .filter_map(|event| match event {
                egui::Event::MouseWheel { unit, delta, .. } => Some(match unit {
                    egui::MouseWheelUnit::Line => delta.y,
                    egui::MouseWheelUnit::Point => delta.y / points_per_line,
                    egui::MouseWheelUnit::Page => delta.y * 20.0,
                }),
                _ => None,
            })
            .sum()
    })
}
