"""Read the Akbari et al. directional selection summary statistics."""

import gzip
from collections.abc import Iterator
from pathlib import Path

import pandas as pd

_FLOAT_COLUMNS = ("AF", "S", "SE", "X", "P_X", "POSTERIOR", "FDR", "CHI2_BE")
_COLUMN_TYPES = {
    "CHROM": "string",
    "POS": "Int64",
    "REF": "string",
    "ALT": "string",
    "ANC": "string",
    "ID": "string",
    "RSID": "string",
    **dict.fromkeys(_FLOAT_COLUMNS, "float64"),
    "FILTER": "string",
}
_MISSING_VALUES = dict.fromkeys(("POS", "ANC", "RSID", *_FLOAT_COLUMNS), "NA")


def iter_selection_statistics(path: str | Path, *, chunksize: int = 250_000) -> Iterator[pd.DataFrame]:
    """Yield typed chunks from the published gzipped TSV in file order."""
    with gzip.open(path, "rt", encoding="utf-8", newline="") as source:
        header = next((line for line in source if not line.startswith("##")), "")
        if header.rstrip("\r\n").split("\t") != list(_COLUMN_TYPES):
            raise ValueError(f"Unexpected selection statistics header in {path}")

        with pd.read_csv(
            source,
            sep="\t",
            header=None,
            names=list(_COLUMN_TYPES),
            dtype=_COLUMN_TYPES,
            keep_default_na=False,
            na_values=_MISSING_VALUES,
            chunksize=chunksize,
        ) as chunks:
            yield from chunks
