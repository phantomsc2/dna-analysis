"""Compare a local kit with modern reference cohorts by allele-frequency distance."""

import os
from collections import Counter

import numpy as np
import pandas as pd
from pgenlib import PgenReader

from compare_myheritage import DATASET, RESOURCES, match_summary, read_chip, read_sample_ids


def report(genotypes, kit, chromosomes, labels, *, validate=False):
    # Each group's sample variance / n estimates the noise in its mean dosage.
    # Subtracting it avoids systematically penalizing small reference cohorts.
    groups = sorted(set(labels))
    scores = []
    cross = []
    for group in groups:
        member = labels == group
        x = genotypes[:, member].astype(float)
        x[x < 0] = np.nan
        n = np.isfinite(x).sum(axis=1)
        mean = np.nanmean(x, axis=1)
        variance = np.nanvar(x, axis=1, ddof=1)
        score = (kit - mean) ** 2 - variance / n
        scores.append(score)
        if validate:
            if not np.all(n == member.sum()):
                raise ValueError("Cross-validation expects complete genotypes")
            delta = genotypes - mean[:, None]
            losses = delta ** 2 - (variance / n)[:, None]
            # Remove the tested individual from its own cohort's mean and variance.
            remaining_var = ((n-1)[:, None] * variance[:, None]
                             - delta[:, member] ** 2 * (n/(n-1))[:, None]) / (n-2)[:, None]
            losses[:, member] = (delta[:, member] * (n/(n-1))[:, None]) ** 2 - remaining_var / (n-1)[:, None]
            cross.append(losses.mean(axis=0))
    scores = np.array(scores)
    if not np.isfinite(scores).all():
        raise ValueError("Insufficient genotype coverage in one or more groups")
    avg = scores.mean(axis=1)
    nearest = np.argsort(avg)
    print(len(kit), "markers,", len(labels), "people,", len(groups), "groups")
    for i in nearest[:8]:
        print(groups[i], sum(labels == groups[i]), round(avg[i], 6))
    print("Omit-one-chromosome winners", Counter(groups[scores[:, chromosomes != c].mean(axis=1).argmin()]
                                                 for c in set(chromosomes)))
    if validate:
        predicted = np.array(groups)[np.argmin(cross, axis=0)]
        print(pd.crosstab(labels, predicted))


def thin(frame):
    frame = frame.sort_values(["chrom", "pos"])
    chosen = []
    for _, part in frame.groupby("chrom"):
        last = -50_000
        for i, pos in part.pos.items():
            if pos - last >= 50_000:
                chosen.append(i)
                last = pos
    return frame.loc[chosen]


def european_panel(markers):
    pvar, = DATASET.rglob("*.pvar")
    chosen = thin(markers)
    lookup = {f"{r.chrom}_{r.pos}_{r.ref}_{r.alt}".encode(): i for i, r in chosen.iterrows()}
    indices, rows = [], []
    with pvar.open("rb") as f:
        next(f)
        for i, line in enumerate(f):
            key = line.split(b"\t", 3)[2]
            if key in lookup:
                indices.append(i)
                rows.append(lookup[key])
    if len(set(rows)) != len(chosen) or len(rows) != len(chosen):
        raise ValueError("PVAR mapping is incomplete or ambiguous")
    panel = pd.read_csv(RESOURCES / "datasets/integrated_call_samples_v3.20130502.ALL.panel", sep="\t")
    metadata = panel[panel.super_pop == "EUR"].set_index("sample")
    ids = read_sample_ids(pvar)
    subset = np.flatnonzero(ids.isin(metadata.index)).astype(np.uint32)
    assert len(subset) == len(metadata) == 503
    g = np.empty((len(indices), len(subset)), dtype=np.int8)
    with PgenReader(os.fsencode(pvar.with_suffix(".pgen")), raw_sample_ct=len(ids), sample_subset=subset) as reader:
        reader.read_list(np.asarray(indices, dtype=np.uint32), g)
    ordered = chosen.loc[rows]
    keep = (g >= 0).all(axis=1)
    report(g[keep], ordered.copies.to_numpy()[keep], ordered.chrom.to_numpy()[keep],
           metadata.loc[ids.iloc[subset], "pop"].to_numpy(), validate=True)


def world_panel(markers):
    folder = RESOURCES / "datasets/hgdp650"
    bim = pd.read_csv(next(folder.glob("*.bim")), sep=r"\s+", header=None,
                      names=["chrom","rs","cm","pos","a1","a2"])
    bim["row"] = bim.index
    shared = markers.merge(bim.drop_duplicates(["chrom", "pos"], keep=False), on=["chrom","pos","rs"])
    # Keep direct, unambiguous allele pairs in either BIM allele order.
    direct = ((shared.a1 == shared.alt) & (shared.a2 == shared.ref)
              | (shared.a2 == shared.alt) & (shared.a1 == shared.ref))
    chosen = thin(shared[direct])
    ids = pd.read_csv(next(folder.glob("*.fam")), sep=r"\s+", header=None)[1]
    metadata = pd.read_csv(folder / "hgdp650_id_pop.txt", sep="\t").set_index("Id")
    labels = metadata.loc[ids, "population"].to_numpy()
    bed = np.memmap(next(folder.glob("*.bed")), dtype=np.uint8, mode="r")
    if bytes(bed[:3]) != b"\x6c\x1b\x01":
        raise ValueError("Expected SNP-major BED")
    packed = bed[3:].reshape((len(bim), (len(ids)+3)//4))[chosen.row]
    codes = ((packed[:,:,None] >> np.array([0,2,4,6], dtype=np.uint8)) & 3).reshape(len(chosen), -1)
    g = np.array([2,-9,1,0], dtype=np.int8)[codes[:, :len(ids)]]
    kit = np.where(chosen.a1 == chosen.alt, chosen.copies, 2-chosen.copies)
    keep = (g >= 0).mean(axis=1) >= .99
    for group in set(labels):
        keep &= (g[:,labels == group] >= 0).sum(axis=1) >= 2
    report(g[keep], kit[keep], chosen.chrom.to_numpy()[keep], labels)


if __name__ == "__main__":
    chip = read_chip()
    matches = match_summary(chip)
    markers = pd.DataFrame(
        [(int(c), int(p), chip[c,p][0], ref, alt, gt) for (c,p),(ref,alt,gt,af,status) in matches.items()
         if status == "PASS" and .1 <= af <= .9 and ref+alt not in {"AT","TA","CG","GC"}],
        columns=["chrom","pos","rs","ref","alt","copies"],
    )
    european_panel(markers)
    world_panel(markers)
