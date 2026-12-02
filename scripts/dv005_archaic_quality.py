"""DV-005 quality gate for already-validated CpG base records.

This module does not parse source VCFs, transfer coordinates, or count sites.
A caller must separately validate the original per-sample mask, SNV/ref/alt
semantics, and unique adjacent mappings with matching reference alleles.
"""
from dataclasses import dataclass
from typing import Optional

@dataclass(frozen=True)
class BaseEvidence:
    mask_pass: bool
    diploid_resolved: bool
    unambiguous_snv: bool
    gq: Optional[float]


def pair_quality(bases: tuple[BaseEvidence, BaseEvidence]) -> dict[str, bool | int]:
    """Report eligibility and missing-GQ positions for a pair (not a result)."""
    if len(bases) != 2:
        raise ValueError('Exactly two CpG bases are required')
    valid = all(b.mask_pass and b.diploid_resolved and b.unambiguous_snv for b in bases)
    missing = sum(b.gq is None for b in bases)
    present = [b.gq for b in bases if b.gq is not None]
    if any(q < 0 for q in present):
        raise ValueError('GQ must be nonnegative or missing')
    return {
        'mask_only': valid,
        'gq20': valid and not missing and all(q >= 20 for q in present),
        'gq30_primary': valid and not missing and all(q >= 30 for q in present),
        'gq40': valid and not missing and all(q >= 40 for q in present),
        'missing_gq_positions': missing,
    }
