"""Read individual-level metadata from the Akbari et al. supplement."""

from pathlib import Path

import pandas as pd

_SAMPLE_COLUMNS = {
    "Genetic version identifier": "genetic_id",
    "Unique individual identifier": "individual_id",
    "Political entity": "political_entity",
    "Latitute": "latitude",  # Spelling in the published workbook.
    "Longitude": "longitude",
    "Data source": "data_source",
    "Date mean in BP in years before 1950 CE": "date_bp",
    "Broad geographic region (N=North, C=Central, SW=Southwest, SE=Southeast, E=East)": "region",
}


def read_sample_metadata(path: str | Path) -> pd.DataFrame:
    """Read Supplementary Table 1, with anonymized coordinates as missing values."""
    samples = pd.read_excel(
        path,
        sheet_name="STable1(22274.individuals)",
        header=1,
        usecols=list(_SAMPLE_COLUMNS),
        dtype="string",
    ).rename(columns=_SAMPLE_COLUMNS)

    for column in ("latitude", "longitude", "date_bp"):
        samples[column] = pd.to_numeric(samples[column], errors="coerce")

    return samples
