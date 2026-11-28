"""Display projection of the native polyhedron-sharing calculation."""

from collections import defaultdict
from dataclasses import dataclass


@dataclass(frozen=True, slots=True)
class PolyhedronTopologyEdge:
    first_id: str
    second_id: str
    kind: str
    orbit_id: str


def topology_node_colors(rows, overrides):
    """Keep distinct coordination types distinguishable in the graph."""
    alternate_colors = ("#007e82", "#db7e30", "#8056a9", "#a24566", "#587b35", "#446bc3")
    assigned = {}
    used = set(overrides.values())
    colors = {}
    for row in sorted(rows, key=lambda item: (item.coordination_number, item.label)):
        orbit = row.polyhedron_orbit_id
        if orbit in overrides:
            colors[orbit] = overrides[orbit]
            continue
        formula = row.label.rsplit(" — ", 1)[-1]
        key = (formula, row.coordination_number, row.geometry_label)
        if key not in assigned:
            preferred = row.default_color
            if preferred in used:
                preferred = next((color for color in alternate_colors if color not in used), preferred)
            assigned[key] = preferred
            used.add(preferred)
        colors[orbit] = assigned[key]
    return colors


def _sharing(document):
    scientific = document.scientific
    contacts = getattr(scientific.crystal_chemistry, "result", None)
    polyhedra = getattr(scientific.polyhedra, "result", None)
    units = getattr(scientific.units, "result", None)
    if contacts is None or polyhedra is None or units is None:
        return None
    cache = document.scene_cache
    key = ("polyhedron-sharing", id(contacts), id(polyhedra), id(units))
    if key not in cache:
        from craft.analysis.coordination_organization import _sharing_analyzer

        analyzer = _sharing_analyzer()
        if analyzer is None:
            return None
        occupied_orbits = {orbit.polyhedron_orbit_id for orbit in polyhedra.polyhedron_orbits
                           if orbit.representative.faces}
        selected = tuple(unit.unit_orbit_id for unit in units.unit_orbits
                         if unit.source_polyhedron_orbit_id in occupied_orbits)
        cache[key] = analyzer.analyze(contacts, polyhedra, units, selected_unit_orbit_ids=selected)
    return cache[key]


def polyhedron_topology_edges(document, meshes) -> tuple[PolyhedronTopologyEdge, ...]:
    """Materialize native edges between the supplied visible polyhedron images.

    The calculator quotient already contains each symmetry image in the
    reference cell. Only its integer translation is needed to place an edge.
    """
    if document is None or not meshes:
        return ()
    sharing = _sharing(document)
    if sharing is None:
        return ()
    keyed = defaultdict(dict)
    for mesh in meshes:
        keyed[mesh.polyhedron_orbit_id, mesh.center_atom_id][mesh.center_translation] = mesh.polyhedron_id
    centers = {
        unit.unit_orbit_id: keyed[unit.source_polyhedron_orbit_id, unit.representative_geometry.center_atom_ref.atom_id]
        for unit in sharing.graph.unit_orbits
    }
    edges = []
    for edge in sharing.sharing_orbits:
        first = centers[edge.first_unit_orbit_id]
        second = centers[edge.second_unit_orbit_id]
        delta = edge.periodic_relation.lattice_translation
        for translation, first_id in first.items():
            second_id = second.get(tuple(a + b for a, b in zip(translation, delta, strict=True)))
            if second_id is not None:
                edges.append(PolyhedronTopologyEdge(first_id, second_id, edge.kind.value, edge.connection_orbit_id))
    return tuple(edges)
