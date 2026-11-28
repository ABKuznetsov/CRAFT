"""User-declared vacancy markers: display positions, never chemical species."""

from __future__ import annotations

from dataclasses import dataclass
from itertools import product
import math
import re


@dataclass(frozen=True, slots=True)
class VacancyMarker:
    id: str
    label: str
    fractional: tuple[float, float, float]
    color: str = "#596579"
    size: float = 0.35  # Cartesian cube edge, in angstroms.
    symmetry_equivalents: bool = False

    def __post_init__(self):
        if not self.id or not self.label.strip():
            raise ValueError("A vacancy marker needs an identifier and a label.")
        if len(self.fractional) != 3 or not all(math.isfinite(x) for x in self.fractional):
            raise ValueError("Vacancy coordinates must be three finite fractional values.")
        object.__setattr__(self, "fractional", tuple(float(x) for x in self.fractional))
        if not math.isfinite(self.size) or self.size <= 0:
            raise ValueError("Vacancy size must be positive and finite.")
        if not re.fullmatch(r"#[0-9a-fA-F]{6}", self.color):
            raise ValueError("Vacancy color must be a hexadecimal RGB color.")


@dataclass(frozen=True, slots=True)
class VacancyInstance:
    marker: VacancyMarker
    cartesian: tuple[float, float, float]


def vacancy_instances(structure, state, bounds) -> tuple[VacancyInstance, ...]:
    """Materialize annotation copies using the source symmetry and display window."""
    if not getattr(state, "vacancy_markers", ()):
        return ()
    matrix = structure.cell.matrix
    operations = getattr(getattr(structure, "space_group", None), "operations", ())
    shifts = tuple(product(*(range(math.floor(low), math.ceil(high)) for low, high in bounds)))
    instances = []
    for marker in state.vacancy_markers:
        if marker.id in state.hidden_vacancy_ids:
            continue
        if marker.symmetry_equivalents:
            images = (operation.apply_fractional(marker.fractional) for operation in operations)
            representatives = set()
            for image in images if operations else (marker.fractional,):
                representatives.add(tuple(round(float(x) % 1.0, 8) % 1.0 for x in image))
            points = (tuple(point[i] + shift[i] for i in range(3))
                      for point in sorted(representatives) for shift in shifts)
        else:
            points = (marker.fractional,)
        for point in points:
            if all(low - 1e-8 <= point[i] < high - 1e-8 for i, (low, high) in enumerate(bounds)):
                cartesian = tuple(float(sum(point[i] * matrix[i, j] for i in range(3))) for j in range(3))
                instances.append(VacancyInstance(marker, cartesian))
    return tuple(instances)
