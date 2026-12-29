"""Integration test for fixed-k clustering, numeric IDs and same-directory reruns.

Run in the fast environment from the project root after postinstall.
"""
import csv
import gzip
import json
import subprocess
import tempfile
from pathlib import Path

import yaml


def rows(path):
    with path.open() as src:
        return list(csv.reader(src, delimiter="\t"))


def run_test(tmp):
    out = tmp / "results"
    config = tmp / "override.yaml"
    counts = tmp / "counts.tsv"
    bed = tmp / "features.bed"
    factors = tmp / "factors.tsv"
    data = rows(Path("demo/counts.tsv"))
    locations = rows(Path("demo/features.bed"))
    by_id = {r[3]: r[:3] for r in locations}
    coords = {}
    for i, row in enumerate(data[1:]):
        fid = f"{len(data) - i - 1:05d}"
        coords[fid] = by_id[row[0]]
        row[0] = fid
    with counts.open("w") as dest:
        csv.writer(dest, delimiter="\t").writerows(data)
    with bed.open("w") as dest:
        csv.writer(dest, delimiter="\t").writerows(coords.values())
    factors.write_text("sample\tsize_factor\n" + "".join(f"{s}\t1\n" for s in data[0][:0:-1]))
    cfg = {
        "input": {"counts": str(counts), "features": str(bed), "size_factors": str(factors)},
        "output": {"dir": str(out)},
        "figures": {"formats": ["png"]},
        "differential": {"method": "none", "top_n": 1800, "min_range": 0},
    }

    def run(*args):
        config.write_text(yaml.safe_dump(cfg))
        subprocess.run(["snakemake", "--configfile", "config/demo.yaml",
                        "config/presets/fast.yaml", str(config), "-j", "3", *args], check=True)

    def assignments():
        with gzip.open(out / "differential/WT_results.tsv.gz", "rt") as src:
            selected = {r["feature_id"] for r in csv.DictReader(src, delimiter="\t")
                        if r["dynamic"] == "TRUE"}
        table = rows(out / "clusters/WT_clusters.tsv")[1:]
        assert len(selected) == len(table) == cfg["differential"]["top_n"]
        assert selected == {r[0] for r in table}
        assert all(coords[r[0]] == r[-3:] for r in table)
        return table

    run()
    fixed = assignments()
    selection = rows(out / "clusters/WT_cluster_selection.tsv")
    assert len(selection) == 2 and selection[1][1:4] == ["10", "fixed_k", "NA"]
    manifest = json.loads((out / "run_manifest.json").read_text())
    assert "DEGreport" not in manifest["versions"]
    assert any(i["role"] == "size_factors" and i["sha256"] for i in manifest["inputs"])
    html = (out / "report.html").read_text()
    assert "knit_image_paths" not in html and html.count("<img ") >= 8
    model = out / "objects/WT_differential.rds"
    stamp = model.stat().st_mtime_ns
    cfg["cluster"] = {"kmeans": {"k_range": [9, 11]}}
    run("--until", "superclusters")
    assert len(rows(out / "clusters/WT_cluster_selection.tsv")) == 4
    assert assignments() == fixed
    cfg["differential"]["top_n"] = 1200
    run("--until", "superclusters")
    assignments()
    assert model.stat().st_mtime_ns == stamp, "Changing top_n refit the model"


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as folder:
        run_test(Path(folder))
    print("Fast path, identifier alignment and incremental reruns passed")
