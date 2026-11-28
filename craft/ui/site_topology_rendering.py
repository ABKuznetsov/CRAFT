"""Draw the native average-site graph, including composition and vacant slots."""

import numpy as np
import pyvista as pv

from craft.presentation.site_topology import site_topology_projection
from craft.ui.render_batches import (SphereInstance, CylinderInstance, build_sphere_batch,
    build_cylinder_batch, group_spheres_by_material, detail_level_for_atom_count)


def draw_site_topology(viewer, reset_camera):
    from craft.ui.viewer import PICK_ATOM, PICK_BOND, _tag_pick_kind
    from craft.ui.chemical_legend import draw_chemical_legend, vacancy_legend_glyph
    from craft.ui.legend import compass_viewport
    from craft.core.vacancies import vacancy_instances

    scene = viewer.native_scene
    projection = site_topology_projection(scene, viewer)
    rows = {row.source_site_id: row for row in viewer.native_presentation.atom_orbits}
    lookup = {(atom.atom_id, atom.cell_translation): atom for atom in scene.atoms}
    detail = detail_level_for_atom_count(len(projection.atom_indices))
    if viewer.show_cell:
        for index, (start, end) in enumerate(scene.unit_cell_edges):
            viewer.plotter.add_mesh(pv.Line(start, end), color='#657180',
                line_width=viewer.cell_line_width, opacity=.7, name=f'site-topology:cell:{index}')
    if viewer.show_bonds:
        edges = []
        for index in projection.contact_indices:
            edge = scene.contacts[index]
            first = lookup[edge.first_atom_id, edge.first_translation]
            second = lookup[edge.second_atom_id, edge.second_translation]
            edges.append(CylinderInstance(first.cartesian, second.cartesian, viewer.bond_radius, index))
        mesh = build_cylinder_batch(edges, detail)
        if mesh is not None:
            _tag_pick_kind(mesh, PICK_BOND)
            viewer.plotter.add_mesh(mesh, color='#758598', smooth_shading=True, name='site-topology:contacts')
    spheres, occupancies, legend, glyphs, labels, points = [], [], [], {}, [], []
    for index in projection.atom_indices:
        atom = scene.atoms[index]
        row = rows.get(atom.source_site_id)
        label = row.composition_label if row is not None else atom.source_site_id
        source_label = row.label if row is not None else atom.source_site_id
        vacant = sum(weight for _, weight in atom.composition) <= 1e-8
        color = viewer.atom_orbit_colors.get(atom.source_site_id,
            '#596579' if vacant else row.default_color if row is not None else '#8793a6')
        if vacant:
            size = .45 * viewer.topology_node_scale
            mesh = pv.Cube(center=atom.cartesian, x_length=size, y_length=size, z_length=size)
            mesh.cell_data['source_index'] = np.full(mesh.n_cells,index,dtype=np.int64)
            _tag_pick_kind(mesh, PICK_ATOM)
            viewer.plotter.add_mesh(mesh,color=color,show_edges=True,edge_color='#343b48',name=f'site-topology:vacancy:{index}')
            item = ('Vacancy',color,source_label)
            glyphs[item] = vacancy_legend_glyph()
        else:
            viewer._append_native_sphere(spheres, occupancies, color,
                SphereInstance(atom.cartesian,.30*viewer.topology_node_scale,index), atom.composition, atom.source_site_id)
            item = (label,color,source_label)
        legend.append(item)
        points.append(atom.cartesian);labels.append(f'{source_label}: {label}')
    for color, instances in group_spheres_by_material(spheres).items():
        mesh = build_sphere_batch(instances,detail)
        if mesh is not None:
            _tag_pick_kind(mesh,PICK_ATOM)
            viewer.plotter.add_mesh(mesh,color=color,smooth_shading=True,name=f'site-topology:nodes:{color}')
    viewer._add_occupancy_spheres(occupancies,detail,pick_kind=PICK_ATOM)
    for marker in dict.fromkeys(row.marker for row in vacancy_instances(viewer.structure,viewer,scene.bounds)):
        item=(f'Vacancy {marker.label}',marker.color,marker.id)
        legend.append(item);glyphs[item]=vacancy_legend_glyph()
    if viewer.show_labels and points:
        viewer.plotter.add_point_labels(points,labels,show_points=False,shape=None,font_size=11)
    if viewer.show_legend and legend:
        draw_chemical_legend(viewer,legend,glyphs)
    if viewer.show_axes:
        viewer.plotter.add_axes(viewport=compass_viewport(viewer),interactive=False,xlabel='a',ylabel='b',zlabel='c')
    else:
        viewer.plotter.hide_axes()
    viewer._enable_polyhedron_picking()
    if reset_camera:
        viewer.plotter.reset_camera()
        viewer.plotter.camera.zoom(1.18)
    viewer.plotter.render()
