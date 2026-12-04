"""Read the published metadata used for the site and regional timeline."""

import csv
import re
from pathlib import Path

import numpy as np
import pandas as pd

_AADR_FIELDS = {
    0: "genetic_id",
    3: "skeletal_code",
    4: "skeletal_element",
    7: "publication",
    9: "date_method",
    10: "calendar_bp",
    12: "published_date",
    13: "age_at_death_or_morphology",
    15: "site",
    16: "country",
    17: "site_latitude",
    18: "site_longitude",
}
_EUROEVOL_PREFIX = "EUROEVOL09-07-201516-34_"
_TERRESTRIAL_PLANT_MATERIAL = {
    "charcoal", "wood", "plant macrofossils", "charred plant macrofossils", "charcoal, charred plant macrofossils",
}


def read_aadr_annotation(path: str | Path) -> pd.DataFrame:
    """Read selected fields from the AADR v66.p1 1240K annotation."""
    annotation = pd.read_csv(
        path,
        sep="\t",
        usecols=list(_AADR_FIELDS),
        dtype="string",
        quoting=csv.QUOTE_NONE,
        na_values=["..", "anonymized"],
    ).set_axis(_AADR_FIELDS.values(), axis="columns")
    for column in ("calendar_bp", "site_latitude", "site_longitude"):
        annotation[column] = pd.to_numeric(annotation[column], errors="coerce")

    # Plot single published calendar intervals and keep the original text for other formats.
    bounds = annotation["published_date"].str.extract(
        r'^"?(?P<start>\d+)\s*[-–]\s*(?P<end>\d+)\s*(?:cal\s*)?(?P<era>BCE|CE)\s*(?:\([^()]*\))?"?$',
        flags=re.IGNORECASE,
    )
    years = bounds[["start", "end"]].apply(pd.to_numeric)
    era = bounds["era"].str.upper()
    calendar = years.mul(era.map({"BCE": 1, "CE": -1}), axis=0).add(era.map({"BCE": 1949, "CE": 1950}), axis=0)
    annotation["published_bp_low"] = calendar.min(axis=1)
    annotation["published_bp_high"] = calendar.max(axis=1)

    return annotation


def read_ancestry_model(path: str | Path) -> pd.DataFrame:
    """Read one published qpAdm table, retaining its fit and uncertainty fields."""
    identifier = "Genetic version identifier"
    return pd.read_csv(path, sep="\t", dtype={identifier: "string"}).rename(columns={identifier: "genetic_id"})


def read_euroevol_dates(directory: str | Path) -> pd.DataFrame:
    """Join the original determinations to their published sites and phases."""
    directory = Path(directory)
    # These exports use legacy text encoding and backslash-escaped quotes.
    options = dict(dtype="string", encoding="cp1252", encoding_errors="replace", escapechar="\\", na_values=["NULL"])
    sites = pd.read_csv(directory / f"{_EUROEVOL_PREFIX}CommonSites.csv", **options).rename(columns={
        "SiteID": "site_id", "SiteName": "site", "Country": "country", "Latitude": "latitude", "Longitude": "longitude",
    })
    phases = pd.read_csv(directory / f"{_EUROEVOL_PREFIX}CommonPhases.csv", **options).rename(columns={
        "SiteID": "site_id", "PhaseCode": "phase_code", "Period": "phase_period",
        "Culture": "culture", "Subculture": "subculture", "Type": "site_type",
    })
    dates = pd.read_csv(directory / f"{_EUROEVOL_PREFIX}C14Samples.csv", **options).rename(columns={
        "C14ID": "determination_id", "SiteID": "site_id", "PhaseCode": "phase_code", "Period": "period",
        "C14Age": "radiocarbon_bp", "C14SD": "radiocarbon_sd", "LabCode": "lab_code",
        "Material": "material", "MaterialSpecies": "species",
    })
    for column in ("radiocarbon_bp", "radiocarbon_sd"):
        dates[column] = pd.to_numeric(dates[column], errors="coerce")
    return dates.merge(sites, on="site_id", how="left", validate="many_to_one").merge(
        phases.dropna(subset=["site_id", "phase_code"]),
        on=["site_id", "phase_code"], how="left", validate="many_to_one",
    )


def calibrate_euroevol_dates(dates: pd.DataFrame) -> pd.DataFrame:
    """Calibrate the plant and wood determinations with IntCal20 and a uniform calendar prior."""
    from iosacal.core import CalibrationCurve

    raw_columns = ["radiocarbon_bp", "radiocarbon_sd"]
    has_measurement = dates[raw_columns].gt(0).fillna(False).all(axis=1)
    eligible = dates.loc[dates["material"].isin(_TERRESTRIAL_PLANT_MATERIAL) & has_measurement]
    curve = np.asarray(CalibrationCurve("intcal20"))
    calendar, expected, curve_sd = curve[np.argsort(curve[:, 0])].T

    # Evaluate IOSACal's Gaussian calibration likelihood on the full yearly grid.
    # Identical determinations share a calibration but retain their own published records.
    intervals = []
    for age, error in eligible[raw_columns].drop_duplicates().itertuples(index=False, name=None):
        variance = error**2 + curve_sd**2
        log_likelihood = -0.5 * ((age - expected) ** 2 / variance + np.log(variance))
        cumulative = np.exp(log_likelihood - log_likelihood.max()).cumsum()
        lower, median, upper = np.interp([0.025, 0.5, 0.975], cumulative / cumulative[-1], calendar)
        intervals.append((age, error, lower, median, upper))

    calibrated = pd.DataFrame(intervals, columns=[*raw_columns, "calendar_bp_low", "calendar_bp", "calendar_bp_high"])
    return eligible.merge(calibrated, on=raw_columns, validate="many_to_one")
