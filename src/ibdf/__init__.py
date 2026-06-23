import io
from pathlib import Path

from .reader import IbdfFile, IbdSegment
from .utils import resolve_samples_file, load_sample_names

IbdfParser = IbdfFile


def open(
    filename: str | Path | io.IOBase,
    mode: str = "rt",
    sample_file: str | Path | None = None,
) -> IbdfParser:
    """
    Open an IBDF v3 file.

    Parameters:
    -----------
    filename : str | Path | io.IOBase
        Path to the IBDF file.

    mode : str
        Open mode. Either 'rt'/'r' for text, or 'rb' for binary.

    sample_file : str | Path | None
        Optional path to companion .samples file. If omitted, resolved automatically.

    Returns:
    --------
        IbdfParser: File-like object yielding TSV formatted segments.
    """
    # Perform some validation checks
    # Check and make sure that the user passed an appropriate mode
    match mode:
        case "r":
            mode = "rb"
        case "rt" | "rb":
            pass
        case _:
            raise ValueError(
                f"Unsupported mode: {mode}. Only 'r', 'rt', and 'rb' are supported."
            )

    # Check and make sure that the filename is an appropriate type
    match filename:
        case str() | Path():
            filename = Path(filename)
            if not filename.is_file():
                raise FileNotFoundError(f"File not found: {filename}")
        case io.IOBase():
            pass
        # We should never reach this default case
        case _:
            raise ValueError(
                f"Unsupported filetype: {type(filename)} for the provided file, {filename}."
            )

    # Resolve companion samples file
    resolved_samples = None
    if sample_file is not None:
        resolved_samples = Path(sample_file)
        if not resolved_samples.is_file():
            raise FileNotFoundError(f"Sample file not found: {sample_file}")
    elif isinstance(filename, Path):
        resolved_samples = resolve_samples_file(filename)

    sample_names = None
    if resolved_samples is not None:
        sample_names = load_sample_names(resolved_samples)

    if isinstance(filename, io.IOBase):
        return IbdfParser(fileobj=filename, sample_names=sample_names, mode=mode)
    else:
        return IbdfParser(filename=filename, sample_names=sample_names, mode=mode)


__all__ = ["open", "IbdfFile", "IbdSegment"]
