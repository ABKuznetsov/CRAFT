"""Keep composition sectors facing the camera while a structure rotates."""

import numpy as np

from craft.ui.render_batches import occupancy_sphere_colors


class CameraFacingOccupancies:
    def __init__(self):
        self.camera = None
        self.observer = None
        self.bindings = []
        self.square_bindings = []
        self.geometry = {}
        self.last_view = None

    def clear(self):
        if self.camera is not None and self.observer is not None:
            self.camera.RemoveObserver(self.observer)
        self.camera = None
        self.observer = None
        self.bindings.clear()
        self.square_bindings.clear()
        self.geometry.clear()
        self.last_view = None

    def _watch_camera(self, camera):
        if self.camera is not camera:
            self.clear()
            self.camera = camera
            self.observer = camera.AddObserver('ModifiedEvent', self._update)

    def watch(self, camera, mesh, instances, detail):
        self._watch_camera(camera)
        self.bindings.append((mesh, tuple(instances), detail))
        indices = np.asarray(mesh.cell_data['occupancy_instance']).copy()
        order = np.argsort(indices, kind='stable')
        groups = np.split(order, np.flatnonzero(np.diff(indices[order])) + 1)
        self.geometry[id(mesh)] = (
            np.asarray(mesh.cell_centers().points - mesh.cell_data['occupancy_center']).copy(),
            indices, {int(indices[group[0]]): group for group in groups if len(group)},
        )
        self.last_view = None
        self._update()

    def watch_squares(self, camera, mesh, markers):
        """Face small environment badges towards the viewer, above their nodes."""
        self._watch_camera(camera)
        self.square_bindings.append((mesh, tuple(markers)))
        self.last_view = None
        self._update()

    def _update(self, *_):
        camera = self.camera
        if camera is None:
            return
        direction = tuple(-x for x in camera.GetDirectionOfProjection())
        up = camera.GetViewUp()
        position = None if camera.GetParallelProjection() else camera.GetPosition()
        view = direction, up, position
        if view == self.last_view:
            return
        self.last_view = view
        for mesh, instances, detail in self.bindings:
            # Shading/normal filters may reorder cells. Their retained cell
            # attributes identify each sphere independently of template order.
            relative_centres, instance_indices, instance_cells = self.geometry[id(mesh)]
            colors = occupancy_sphere_colors(instances, detail, direction, up, position,
                relative_centres=relative_centres, instance_indices=instance_indices, instance_cells=instance_cells)
            if len(colors) == mesh.n_cells:
                mesh.cell_data['occupancy_rgb'][:] = colors
        for mesh, markers in self.square_bindings:
            points = []
            for center, radius in markers:
                center = np.asarray(center, dtype=float)
                normal = np.asarray(direction if position is None else np.asarray(position) - center,
                                    dtype=float)
                normal /= max(np.linalg.norm(normal), 1e-12)
                right = np.cross(np.asarray(up), normal)
                if np.linalg.norm(right) < 1e-8:
                    right = np.cross(np.eye(3)[np.argmin(np.abs(normal))], normal)
                right /= np.linalg.norm(right)
                vertical = np.cross(normal, right)
                origin = center + 1.02 * radius * normal
                points.extend(origin + .32 * radius * (x * right + y * vertical)
                              for x, y in ((-1,-1),(1,-1),(1,1),(-1,1)))
            mesh.points = np.asarray(points)
