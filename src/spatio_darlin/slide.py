"""Resolve slide files shared by the lineage and RNA stages."""

import gzip
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory

from .config import sample_dir


def slide_source(config, sample, suffix):
    """Select the input file without unpacking it or creating a cache."""
    source = config["paths"]["images"] / f"{sample}-{suffix}"
    if source.is_file():
        return source

    archive = source.with_suffix(source.suffix + ".gz")
    if not archive.is_file():
        raise FileNotFoundError(f"Missing slide file. Expected {source} or {archive}.")

    return archive


def slide_file(config, sample, suffix):
    """Unpack a compressed slide file once for all loci."""
    archive = slide_source(config, sample, suffix)
    if archive.suffix != ".gz":
        return archive
    cache = sample_dir(config, sample) / "intermediate" / "images"
    target = cache / archive.stem
    if target.exists() and target.stat().st_mtime_ns >= archive.stat().st_mtime_ns:
        return target

    # Publish a complete file only after gzip has checked the entire stream.
    cache.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=cache) as tmp:
        unpacked = Path(tmp) / archive.stem
        with gzip.open(archive, "rb") as src, unpacked.open("wb") as dst:
            shutil.copyfileobj(src, dst, length=1024 * 1024)
        unpacked.replace(target)
    return target
