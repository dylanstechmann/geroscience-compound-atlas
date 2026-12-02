"""Atlas module: Ingest, normalize, and manage evidence graphs for geroscience compounds."""

from __future__ import annotations

import importlib
from typing import Any

_LAZY_EXPORTS: dict[str, tuple[str, str]] = {
    "Assay": (".models", "Assay"),
    "Compound": (".models", "Compound"),
    "Document": (".models", "Document"),
    "EvidenceEdge": (".models", "EvidenceEdge"),
    "EvidenceGrade": (".models", "EvidenceGrade"),
    "HallmarkSlug": (".models", "HallmarkSlug"),
    "Modality": (".models", "Modality"),
    "Target": (".models", "Target"),
    "canonicalize_smiles": (".normalize", "canonicalize_smiles"),
}

__all__ = [
    "Assay",
    "Compound",
    "Document",
    "EvidenceEdge",
    "EvidenceGrade",
    "HallmarkSlug",
    "Modality",
    "Target",
    "canonicalize_smiles",
]


def __getattr__(name: str) -> Any:
    if name in _LAZY_EXPORTS:
        module_name, attr_name = _LAZY_EXPORTS[name]
        module = importlib.import_module(module_name, __name__)
        value = getattr(module, attr_name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
