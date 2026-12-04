"""Audit the local build-37 MyHeritage export and compare aggregate panel concordance."""

import csv
import gzip
import io
import os
import re
from collections import Counter
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from pgenlib import PgenReader

from dna_analysis.plink import read_sample_ids

RESOURCES = Path(__file__).resolve().parents[1] / "resources"
DATASET = RESOURCES / "datasets" / "akbari-et-al-2026-directional-selection"
AUTOSOMES = {str(n) for n in range(1, 23)}


def read_chip():
    with ZipFile(RESOURCES / "MyHeritage_raw_dna_data.zip") as archive:
        member, = [name for name in archive.namelist() if name.endswith(".csv")]
        with io.TextIOWrapper(archive.open(member), encoding="utf-8-sig") as source:
            metadata = []
            for line in source:
                if not line.startswith("#"):
                    break
                metadata.append(line.strip())
            if "##reference=build37" not in metadata or not any("forward (+) strand" in s for s in metadata):
                raise ValueError("Expected build 37 forward-strand genotypes")
            fields = next(csv.reader([line]))
            if fields != ["RSID", "CHROMOSOME", "POSITION", "RESULT"]:
                raise ValueError(f"Unexpected CSV columns {fields}")
            rows = list(csv.reader(source))
    ids = Counter(row[0] for row in rows)
    positions = Counter((c, p) for _, c, p, _ in rows)
    counts = Counter()
    chip = {}
    for rs, chrom, pos, gt in rows:
        if chrom not in AUTOSOMES:
            counts["non-autosomal"] += 1
        elif gt == "--":
            counts["autosomal no-call"] += 1
        elif not re.fullmatch("[ACGT]{2}", gt):
            counts["non-SNV call"] += 1
        elif ids[rs] > 1 or positions[chrom, pos] > 1:
            counts["duplicate ID or coordinate"] += 1
        else:
            chip[chrom, pos] = rs, gt
    print("Chip rows", len(rows), "exclusions", dict(counts), "eligible", len(chip))
    return chip


def match_summary(chip):
    seen = set()
    matches = {}
    ambiguous = set()
    path, = DATASET.glob("Selection*.tsv.gz")
    with gzip.open(path, "rt") as source:
        header = next(line for line in source if not line.startswith("##")).split()
        indexes = [header.index(k) for k in ("REF", "ALT", "RSID", "AF", "FILTER")]
        if header[:2] != ["CHROM", "POS"]:
            raise ValueError("Unexpected coordinate columns")
        for line in source:
            chrom, pos, _ = line.split("\t", 2)
            key = chrom, pos
            if key not in chip:
                continue
            seen.add(key)
            fields = line.rstrip().split("\t")
            ref, alt, rs, af, status = (fields[i] for i in indexes)
            chip_id, gt = chip[key]
            if (rs != chip_id or not re.fullmatch(r"rs\d+", rs)
                    or not re.fullmatch("[ACGT]{2}", ref + alt)
                    or ref == alt or not set(gt) <= {ref, alt}):
                continue
            if key in matches:
                ambiguous.add(key)
            matches[key] = ref, alt, gt.count(alt), float(af), status
    for key in ambiguous:
        del matches[key]
    print("QC table coordinate hits", len(seen), "unique allele and rsID matches", len(matches))
    return matches


def spaced_markers(matches):
    selected = {}
    last = {}
    for chrom, pos in sorted(matches, key=lambda k: (int(k[0]), int(k[1]))):
        ref, alt, copies, af, status = matches[chrom, pos]
        if (status == "PASS" and 0.1 <= af <= 0.9 and {ref, alt} not in ({"A", "T"}, {"C", "G"})
                and int(pos) - last.get(chrom, -500_000) >= 500_000):
            selected[f"{chrom}\t{pos}".encode()] = (ref.encode(), alt.encode(), copies)
            last[chrom] = int(pos)
    return selected


def compare_panel(selected):
    pvar, = DATASET.rglob("*.pvar")
    indices = []
    dosages = []
    hits = Counter()
    with pvar.open("rb") as source:
        if next(source).split() != [b"#CHROM", b"POS", b"ID", b"REF", b"ALT"]:
            raise ValueError("Unexpected PVAR header")
        for i, line in enumerate(source):
            chrom, pos, _, ref, alt = line.split()
            key = chrom + b"\t" + pos
            if key in selected and selected[key][:2] == (ref, alt):
                hits[key] += 1
                indices.append(i)
                dosages.append(selected[key][2])
    if len(hits) != len(selected) or max(hits.values()) != 1:
        raise ValueError("Selected markers do not map one-to-one to PVAR allele records")
    ids = read_sample_ids(pvar)
    modern = ids.str.fullmatch(r"(HG|NA)\d{5}").to_numpy(dtype=bool)
    if modern.sum() != 503 or len(ids) != 16_339:
        raise ValueError("Unexpected ancient / modern sample composition")
    equal = np.zeros(len(ids), dtype=int)
    called = np.zeros_like(equal)
    with PgenReader(os.fsencode(pvar.with_suffix(".pgen")), raw_sample_ct=len(ids)) as reader:
        if reader.get_variant_ct() != i + 1:
            raise ValueError("PVAR and PGEN variant counts differ")
        for start in range(0, len(indices), 128):
            block = np.array(indices[start:start + 128], dtype=np.uint32)
            gt = np.empty((len(block), len(ids)), dtype=np.int8)
            reader.read_list(block, gt)
            equal += (gt == np.array(dosages[start:start + 128])[:, None]).sum(axis=0)
            called += (gt >= 0).sum(axis=0)
    print("PVAR rows", i + 1, "spaced markers", len(indices))
    for label, group in [("Modern EUR", modern), ("Ancient", ~modern)]:
        keep = group & (called >= 0.95 * len(indices))
        print(label, "retained", keep.sum(), "of", group.sum(), "joint calls min/max",
              called[group].min(), called[group].max())
        if keep.any():
            print("Exact genotype concordance 5th/median/95th percentiles",
                  np.percentile(equal[keep] / called[keep], [5, 50, 95]))


if __name__ == "__main__":
    compare_panel(spaced_markers(match_summary(read_chip())))
