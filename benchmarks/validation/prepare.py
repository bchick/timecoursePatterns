"""Prepare the White et al. raw counts and optional local T-cell inputs."""
import argparse
import csv
import hashlib
from pathlib import Path


def check(condition, message):
    if not condition:
        raise ValueError(message)


def write(out, name, samples, rows):
    folder = out / (name + "_input")
    folder.mkdir()
    ids = [s[0] for s in samples]
    check(len(set(ids)) == len(ids), "Duplicate samples")
    with (folder / "samplesheet.tsv").open("w") as dest:
        writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample", "time", "group", "replicate"])
        writer.writerows(samples)
    with (folder / "counts.tsv").open("w") as dest:
        writer = csv.writer(dest, delimiter="\t", lineterminator="\n")
        writer.writerow(["feature_id"] + ids)
        for key, vals in rows:
            check(len(vals) == len(ids) and all(x.isdigit() for x in vals), f"Invalid counts for {key}")
            writer.writerow([key] + vals)


def load_columns(data, names, feature_counts=False):
    header = next(data)
    if feature_counts:
        header = [Path(s).name.split(".")[0] for s in header]
    check(all(header.count(n) == 1 for n in names), "Missing or duplicated count column")
    cols = [header.index(n) for n in names]
    rows = {}
    for row in data:
        check(len(row) == len(header) and row[0] and row[0] not in rows, "Malformed row or duplicate ID")
        rows[row[0]] = [row[i] for i in cols]
    return rows


def zebrafish(src, out):
    # Figshare 25858966 v1. Verify the exact exports before using sample order.
    hashes = {
        "fish_samples.csv": "91ae59bbc226aa11c1f33810d70a0f18e141c32e04cd14023127645f803b382e",
        "fish_counts.csv": "8a04a9a5adc92b3b7b59ccd5bc45f50e32f540f3e8eeaa86e1c15ef4a90002b0",
    }
    for name, digest in hashes.items():
        check(hashlib.sha256((src / name).read_bytes()).hexdigest() == digest, f"Checksum mismatch for {name}")
    with (src / "fish_samples.csv").open() as f:
        sheet = list(csv.DictReader(f))
    stages = list(dict.fromkeys(r["stageName"] for r in sheet))
    check(len(set(r["accession_number"] for r in sheet)) == len(sheet) == 90, "Invalid accessions")
    check(len(stages) == 18, "Unexpected time grid")
    samples = [(f"{s}-{i}", t, "embryo", i) for t, s in enumerate(stages, 1) for i in range(1, 6)]
    check([r["sampleName"] for r in sheet] == [r[0] for r in samples], "Unexpected sample order")
    with (src / "fish_counts.csv").open() as f:
        # Exclude the second block of pre-normalized values.
        fish = load_columns(csv.reader(f), [s[0] + " count" for s in samples])
    for name, reps in [("discovery", (1, 2, 3)), ("validation", (4, 5)), ("all", range(1, 6))]:
        ix = [i for i, r in enumerate(samples) if r[-1] in reps]
        write(out, name, [samples[i] for i in ix], ((k, [v[i] for i in ix]) for k, v in fish.items()))


def read_fc(path, names):
    with path.open() as f:
        check(next(f).startswith("# Program:featureCounts"), "Expected a featureCounts table")
        return load_columns(csv.reader(f, delimiter="\t"), names, feature_counts=True)


def tcells(out, wt, matrix, rna_dir):
    with (wt / "counts.tsv").open() as f:
        tab = csv.reader(f, delimiter="\t")
        names = next(tab)[1:]
        wtdata = {r[0]: r[1:] for r in tab}
    ko = [(f"D{d}_KO{suffix}_REP{i}", d, "KO", i)
          for d, suffix in [(3, ""), (5, ""), (8, "_TE_Exp2")] for i in (1, 2)]
    atac = read_fc(matrix, names + [r[0] for r in ko])
    check(all(atac[k][:len(names)] == v for k, v in wtdata.items()), "WT source mismatch")
    write(out, "ko", ko, ((k, atac[k][len(names):]) for k in wtdata))

    rna = {}
    meta = []
    for day, ids in [(3, ["BM_D3_WT1_S1_R1_001", "BM_D3_WT2_S2_R1_001"]),
                     (5, ["d5BM_WT1_S73_R1_001", "d5BM_WT2_S74_R1_001", "d5BM_WT3_S75_R1_001"]),
                     (8, ["WT_TE2_S2_R1_001", "WT_TE3_S3_R1_001"])]:
        path, = rna_dir.glob(f"GSE227634_featureCounts.d{day}.*.txt")
        counts = read_fc(path, ids)
        if not rna:
            rna = counts
        else:
            check(rna.keys() == counts.keys(), "Gene ID mismatch between days")
            for key in rna:
                rna[key].extend(counts[key])
        meta.extend((s, day, "WT", s) for s in ids)
    write(out, "rna", meta, rna.items())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--tcells", type=Path, nargs=3, metavar=("WT_DIR", "ATAC_FILE", "RNA_DIR"))
    args = parser.parse_args()
    args.output.mkdir(exist_ok=True, parents=True)
    zebrafish(args.source, args.output)
    if args.tcells:
        tcells(args.output, *args.tcells)
