"""Data-only cache of a completed inorganic analysis in a CRAFT project.

The stored graph is a bounded table of values and backward links. The decoder
does not use pickle, dynamically import file-supplied types, or run a calculator.
"""

from base64 import b64decode, b64encode
from dataclasses import fields, is_dataclass
from enum import Enum
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from importlib import import_module
import json
import zlib
from collections.abc import Mapping

import cristma

from craft.core.scientific_cache import ScientificResultSlot, ScientificResultSlots


_VERSION = 1
_RAW_LIMIT = 16 * 1024 * 1024
_BLOB_LIMIT = 4 * 1024 * 1024
# This is a fixed list of trusted, data-only modules. Unsupported results
# still save normally and use the calculator on the next load.
_VALUE_MODULES = (
    "craft.core.scientific_cache",
    "craft.analysis.chemical_classification",
    "craft.analysis.coordination_boundaries",
    "craft.analysis.coordination_organization",
    "craft.analysis.inorganic_classification",
    "cristma.chemistry.analyzer",
    "cristma.chemistry.classification",
    "cristma.chemistry.composition",
    "cristma.chemistry.evidence",
    "cristma.chemistry.grammar",
    "cristma.chemistry.species",
    "cristma.crystal_chemistry.contact_analysis",
    "cristma.crystal_chemistry.incidence_orbits",
    "cristma.crystal_chemistry.models",
    "cristma.crystal_chemistry.orbit_contacts",
    "cristma.crystal_chemistry.periodic_connectivity",
    "cristma.crystal_chemistry.polyhedra",
    "cristma.crystal_chemistry.polyhedron_orbits",
    "cristma.crystal_chemistry.polyhedron_sharing",
    "cristma.crystal_chemistry.representation",
    "cristma.crystal_chemistry.rings",
    "cristma.crystal_chemistry.shell_orbits",
    "cristma.crystal_chemistry.structural_blocks",
    "cristma.crystal_chemistry.structural_graph",
    "cristma.crystal_chemistry.structural_units",
    "cristma.crystallography.asu_mapping",
    "cristma.crystallography.periodic_relation",
    "cristma.crystallography.symmetry_context",
    "cristma.crystallography.symmetry_pairs",
    "cristma.diagnostics",
    "cristma.structure.identity",
    "cristma.symmetry.affine",
)
_CONTAINERS = {"tuple": tuple, "list": list, "set": set, "frozenset": frozenset}
_CONTAINER_TAGS = {value: tag for tag, value in _CONTAINERS.items()}


@lru_cache(maxsize=1)
def _value_classes():
    result = {}
    for name in _VALUE_MODULES:
        try:
            module = import_module(name)
        except ModuleNotFoundError as error:
            if error.name != name:
                raise
            continue
        for cls in vars(module).values():
            if (isinstance(cls, type) and cls.__module__ == name
                    and (is_dataclass(cls) or issubclass(cls, Enum))):
                result[f"{name}.{cls.__name__}"] = cls
    return result


@lru_cache(maxsize=None)
def _field_names(cls):
    return tuple(field.name for field in fields(cls) if field.init)


def _json(value):
    return json.dumps(value, ensure_ascii=False, allow_nan=False, separators=(",", ":")).encode("utf-8")


def _signature(document, settings):
    from craft.analysis.cristma_inorganic import NativeInorganicSnapshot
    from craft.analysis.inorganic_classification import InorganicClassification

    return sha256(_json([
        _VERSION, cristma.__version__,
        NativeInorganicSnapshot.__dataclass_fields__["tool_version"].default,
        InorganicClassification.__dataclass_fields__["method_version"].default,
        document.canonical_structure_identity(), document.native_settings.get_config(), settings,
    ])).hexdigest()


def _pack(root, structure):
    records, seen, visiting = [], {}, set()
    classes = {cls: name for name, cls in _value_classes().items()}

    def value(obj):
        cls = type(obj)
        if cls in (str, int, float, bool, type(None)):
            return obj
        if obj is structure:
            return []
        identity = id(obj)
        if identity in seen:
            return [seen[identity]]
        if identity in visiting:
            raise ValueError("Circular reference in analysis")
        visiting.add(identity)
        if cls is Fraction:
            record = ["fraction", obj.numerator, obj.denominator]
        elif cls in _CONTAINER_TAGS:
            record = [_CONTAINER_TAGS[cls], [value(item) for item in obj]]
        elif isinstance(obj, Mapping):
            record = ["mapping", [[value(key), value(item)] for key, item in obj.items()]]
        elif cls in classes and isinstance(obj, Enum):
            record = ["enum", classes[cls], value(obj.value)]
        elif cls in classes:
            record = ["data", classes[cls], [value(getattr(obj, name)) for name in _field_names(cls)]]
        else:
            raise ValueError(f"Unregistered analysis value: {cls.__name__}")
        visiting.remove(identity)
        index = len(records)
        records.append(record)
        seen[identity] = index
        return [index]

    return [value(root), records]


def _unpack(payload, structure):
    root, records = payload
    if not isinstance(records, list):
        raise ValueError("Invalid analysis records")
    objects = []
    classes = _value_classes()

    def value(raw):
        if type(raw) in (str, int, float, bool, type(None)):
            return raw
        if isinstance(raw, list):
            if not raw:
                return structure
            if len(raw) == 1 and type(raw[0]) is int and 0 <= raw[0] < len(objects):
                return objects[raw[0]]
        raise ValueError("Invalid analysis reference")

    for record in records:
        tag, *args = record
        if tag in _CONTAINERS:
            obj = _CONTAINERS[tag](value(item) for item in args[0])
        elif tag == "fraction":
            obj = Fraction(*args)
        elif tag == "mapping":
            obj = {value(key): value(item) for key, item in args[0]}
        elif tag == "enum" and issubclass(classes[args[0]], Enum):
            obj = classes[args[0]](value(args[1]))
        elif tag == "data" and is_dataclass(classes[args[0]]):
            cls = classes[args[0]]
            obj = cls(**dict(zip(_field_names(cls), map(value, args[1]), strict=True)))
        else:
            raise ValueError("Invalid analysis record")
        objects.append(obj)
    return value(root)


def _complete_inorganic(slots, fingerprint):
    if not isinstance(slots, ScientificResultSlots) or slots.molecular is not None:
        return False
    required = ("chemistry", "crystal_chemistry", "polyhedra", "units", "unit_graph",
                "inorganic_classification", "representation", "connectivity", "blocks", "rings")
    return all(isinstance(slot := getattr(slots, name), ScientificResultSlot)
               and slot.request_key.structure_fingerprint == fingerprint for name in required)


def encode_analysis(document, settings):
    fingerprint = document.canonical_structure_identity()
    if document.analysis_stage != "rings" or not _complete_inorganic(document.scientific, fingerprint):
        return None
    try:
        encoded = _json(_pack(document.scientific, document.structure))
        if len(encoded) > _RAW_LIMIT:
            return None
        blob = b64encode(zlib.compress(encoded)).decode("ascii")
        if len(blob) > _BLOB_LIMIT:
            return None
        return {"signature": _signature(document, settings), "data": blob}
    except (TypeError, ValueError, RecursionError, OverflowError):
        return None


def restore_analysis(document, settings, cached):
    """Restore a compatible cache; return False if a fresh analysis is needed."""
    if not isinstance(cached, dict) or cached.get("signature") != _signature(document, settings):
        return False
    try:
        blob = cached["data"]
        if not isinstance(blob, str) or len(blob) > _BLOB_LIMIT:
            return False
        stream = zlib.decompressobj()
        raw = stream.decompress(b64decode(blob, validate=True), _RAW_LIMIT + 1)
        if len(raw) > _RAW_LIMIT or not stream.eof or stream.unused_data:
            return False
        slots = _unpack(json.loads(raw), document.structure)
        if not _complete_inorganic(slots, document.canonical_structure_identity()):
            return False

        from craft.adapters.cristma_contacts_presentation import project_contacts
        from craft.analysis.structure_profile import resolve_structure_profile

        contacts = project_contacts(slots.crystal_chemistry.result)
        profile = resolve_structure_profile(slots.chemistry.result.classification, document.requested_profile)
    except (TypeError, ValueError, KeyError, AttributeError, IndexError, ArithmeticError,
            RecursionError, zlib.error):
        return False
    document.scientific = slots
    document.contact_presentation = contacts
    document.profile_decision = profile
    document.analysis_stage = "rings"
    document._refresh_warnings()
    return True
