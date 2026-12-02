"""Read the biallelic PLINK2 files in the Akbari et al. release."""

import csv
import os
from collections.abc import Iterator
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

_PVAR_COLUMNS = {
    "#CHROM": "chromosome",
    "POS": "position",
    "ID": "variant_id",
    "REF": "ref",
    "ALT": "alt",
}
_PVAR_DTYPES = dict.fromkeys(_PVAR_COLUMNS, "string")
_PVAR_DTYPES["POS"] = "int64"


def read_sample_ids(prefix: str | Path) -> pd.Series:
    """Return the sample IDs in genotype-file order."""
    samples = pd.read_csv(
        Path(prefix).with_suffix(".psam"),
        sep="\t",
        usecols=["#IID"],
        dtype="string",
        keep_default_na=False,
    )
    return samples["#IID"].rename("sample_id")


def iter_sample_variants(
    prefix: str | Path,
    sample_id: str,
    *,
    chunksize: int = 250_000,
) -> Iterator[pd.DataFrame]:
    """Yield the GRCh37 sites with an alternate-allele call for one sample."""
    try:
        from pgenlib import PgenReader
    except ImportError as error:
        raise ImportError("Install pgenlib in this notebook kernel. See the project README.") from error

    prefix = Path(prefix)
    sample_ids = read_sample_ids(prefix)
    matches = np.flatnonzero(sample_ids.eq(sample_id).to_numpy())
    if len(matches) != 1:
        raise ValueError(f"Expected a unique PLINK2 sample ID, got {sample_id!r} ({len(matches)} matches)")

    with (
        PgenReader(
            os.fsencode(prefix.with_suffix(".pgen")),
            raw_sample_ct=len(sample_ids),
            sample_subset=matches.astype(np.uint32),
        ) as reader,
        pd.read_csv(
            prefix.with_suffix(".pvar"),
            sep="\t",
            usecols=list(_PVAR_COLUMNS),
            dtype=_PVAR_DTYPES,
            keep_default_na=False,
            chunksize=chunksize,
        ) as batches,
    ):
        end = 0
        for variants in batches:
            start = end
            end += len(variants)
            calls = np.empty((len(variants), 1), dtype=np.int8)
            reader.read_range(start, end, calls)
            alt_copies = calls[:, 0]
            carries_alt = alt_copies > 0
            if carries_alt.any():
                carried = variants.loc[carries_alt].rename(columns=_PVAR_COLUMNS)
                carried["alt_copies"] = alt_copies[carries_alt]
                yield carried

        if end != reader.get_variant_ct():
            raise ValueError(f"PLINK2 row count differs between .pvar and .pgen for {prefix}")


def write_sample_variants(prefix: str | Path, sample_id: str, destination: str | Path) -> int:
    """Write the complete list to a TSV and return the number of carried variants."""
    destination = Path(destination)
    count = 0
    with TemporaryDirectory(dir=destination.parent) as temporary_dir:
        temporary_file = Path(temporary_dir) / destination.name
        with temporary_file.open("w", encoding="utf-8", newline="") as output:
            csv.writer(output, delimiter="\t", lineterminator="\n").writerow([*_PVAR_COLUMNS.values(), "alt_copies"])
            for variants in iter_sample_variants(prefix, sample_id):
                variants.to_csv(output, sep="\t", index=False, header=False)
                count += len(variants)
        temporary_file.replace(destination)

    return count
