"""Apply an explicit atom-site visibility choice to its periodic copies."""


def set_atom_visibility(document, source_site_id, visible):
    try:
        row = document.inorganic_presentation().atom_orbit(str(source_site_id))
    except KeyError:
        return False
    visual = document.visual
    if visible:
        visual.hidden_atom_orbit_ids.discard(row.source_site_id)
        atom_ids = frozenset(row.atom_ids)
        visual.hidden_atom_instance_keys.difference_update({
            key for key in visual.hidden_atom_instance_keys if key[0] in atom_ids
        })
    else:
        visual.hidden_atom_orbit_ids.add(row.source_site_id)
    return True
