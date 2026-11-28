"""Filter native periodic site/contact records for a labelled graph display."""

from dataclasses import dataclass

from craft.presentation.inorganic_scene import visible_atoms


@dataclass(frozen=True, slots=True)
class SiteTopologyProjection:
    atom_indices: tuple[int, ...]
    contact_indices: tuple[int, ...]


def has_partial_ligands(mesh) -> bool:
    """Flag known underoccupied ligand sites in the average coordination model.

    This is a display attribute, not a claim about a local defect configuration.
    Fully occupied substitutions and unknown compositions do not imply vacancies.
    """
    return any(composition and sum(weight for _, weight in composition) < 1. - 1e-8
               for composition in mesh.vertex_compositions)


def site_topology_projection(scene, state) -> SiteTopologyProjection:
    atoms = visible_atoms(scene, state)
    visible = {(atom.atom_id, atom.cell_translation) for atom in atoms}
    occupied = {(atom.atom_id, atom.cell_translation) for atom in atoms
                if sum(weight for _, weight in atom.composition) > 1e-8}
    return SiteTopologyProjection(
        tuple(index for index, atom in enumerate(scene.atoms)
              if (atom.atom_id, atom.cell_translation) in visible),
        tuple(index for index, edge in enumerate(scene.contacts)
              if edge.contact_orbit_id not in state.hidden_contact_orbit_ids
              and (edge.first_atom_id, edge.first_translation) in occupied
              and (edge.second_atom_id, edge.second_translation) in occupied),
    )
