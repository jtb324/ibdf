import os
from pathlib import Path


def align_up(offset: int) -> int:
    """Round up offset to the next 32-byte boundary (AVX2 compatibility)."""
    return (offset + 31) & ~31


def resolve_samples_file(ibdf_path: str | Path) -> Path | None:
    """
    Attempt to find a companion .samples file for the given .ibdf path.
    Checks:
    1. Replacing suffix with .samples (e.g., data.ibdf -> data.samples)
    2. Appending .samples (e.g., data.ibdf -> data.ibdf.samples)
    """
    path = Path(ibdf_path)
    # Check 1: replace suffix
    sibling_1 = path.with_suffix(".samples")
    if sibling_1.is_file():
        return sibling_1

    # Check 2: append .samples
    sibling_2 = path.with_name(path.name + ".samples")
    if sibling_2.is_file():
        return sibling_2

    return None


def load_sample_names(samples_path: Path) -> list[str]:
    """Load sample names from a .samples file, one name per line."""
    return samples_path.read_text(encoding="utf-8").splitlines()
