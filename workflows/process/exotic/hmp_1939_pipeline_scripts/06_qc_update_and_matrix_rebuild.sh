#!/bin/bash
set -euo pipefail

WORK=/fs/scratch/PAS1695/projects/oromic/shotgun/HMP_exotic_krakenuniq_20261129
DOWN="$WORK/downstream"
BAK="$WORK/downstream_bracken10k_bak_$(date +%Y%m%d_%H%M%S)"

DUP_REP=$(find "$WORK/reports" -name "*.k2compat.report.tsv" | while IFS= read -r rep; do
    awk -F'\t' '$5==1 {n++} END{if (n>1) print FILENAME}' "$rep"
done | wc -l)

BAD_BRK=$(find "$WORK/bracken" -name "*.bracken.S.tsv" | while IFS= read -r brk; do
    awk -F'\t' 'NR>1 {c[$2]++} END{if (NR<=1) print FILENAME; else for (k in c) if (c[k]>1) {print FILENAME; break}}' "$brk"
done | wc -l)

echo "Done: $(ls -1 "$WORK/done" | wc -l) / 1939 | Duplicated reports: $DUP_REP | Bad Bracken: $BAD_BRK"

cp -a "$DOWN" "$BAK"

python3 - "$DOWN" "$BAK" <<'PY'
import csv, statistics, sys
from collections import defaultdict
from pathlib import Path

down, bak = map(Path, sys.argv[1:])
qc_rows = list(csv.DictReader((bak / "qc_all_samples.tsv").open(newline="", encoding="utf-8"), delimiter="\t"))

passed_samples = []
excluded_rows = []
updated_qc = []
site_stats = defaultdict(lambda: {"total": 0, "passed": 0, "excluded": 0, "brk_reads": []})

for r in qc_rows:
    tot = int(r["total_reads"])
    brk_reads = int(float(r["bracken_species_reads"])) if r["bracken_species_reads"] else 0
    has_brk = r["bracken_exists"].strip().lower() == "true" and int(r["n_species"]) > 0
    ok = has_brk and (tot >= 10000)

    r_new = dict(r)
    r_new["qc_pass"] = "True" if ok else "False"
    st = site_stats[r["site"]]
    st["total"] += 1

    if ok:
        r_new["exclude_reason"] = ""
        passed_samples.append(r["sample"])
        st["passed"] += 1
        st["brk_reads"].append(brk_reads)
    else:
        r_new["exclude_reason"] = "no_bracken_output" if not has_brk else "total_reads_lt_10000"
        excluded_rows.append(r_new)
        st["excluded"] += 1

    updated_qc.append(r_new)

with (down / "qc_all_samples.tsv").open("w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=qc_rows[0].keys(), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(updated_qc)

with (down / "qc_excluded_samples.tsv").open("w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=qc_rows[0].keys(), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(excluded_rows)

with (down / "qc_site_summary.tsv").open("w", newline="", encoding="utf-8") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["site", "total_samples", "passed_samples", "excluded_samples", "pass_rate_pct", "median_bracken_reads_passed"])
    for site in sorted(site_stats):
        d = site_stats[site]
        rate = f"{(d['passed'] / d['total'] * 100):.2f}" if d["total"] else "0.00"
        med = int(statistics.median(d["brk_reads"])) if d["brk_reads"] else 0
        w.writerow([site, d["total"], d["passed"], d["excluded"], rate, med])

print(f"QC Done: Passed={len(passed_samples)} | Excluded={len(excluded_rows)} | Backup={bak.name}")
PY

python3 - "$WORK" "$DOWN" <<'PY'
import csv
import sys
from pathlib import Path

work, down = Path(sys.argv[1]), Path(sys.argv[2])
qc_rows = list(csv.DictReader((down / "qc_all_samples.tsv").open(newline="", encoding="utf-8"), delimiter="\t"))
passed = [r for r in qc_rows if r["qc_pass"] == "True"]
passed_ids = [r["sample"] for r in passed]

sp_names = {}
with (down / "bracken_species_counts.tsv").open(newline="", encoding="utf-8") as f:
    for row in csv.reader(f, delimiter="\t"):
        if row and row[0] != "taxonomy_id":
            sp_names[row[0]] = row[1]

sample_counts = {sid: {} for sid in passed_ids}
for r in passed:
    sid, site = r["sample"], r["site"]
    brk_path = work / "bracken" / site / f"{sid}.bracken.S.tsv"
    if not brk_path.is_file() or brk_path.stat().st_size == 0:
        raise SystemExit(f"Missing or empty Bracken file: {brk_path}")
    with brk_path.open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            tid = row["taxonomy_id"].strip()
            name = row["name"].strip()
            cnt = int(float(row["new_est_reads"]))
            if tid not in sp_names:
                sp_names[tid] = name
            sample_counts[sid][tid] = sample_counts[sid].get(tid, 0) + cnt

sorted_tids = sorted(sp_names.keys(), key=lambda x: (int(x) if x.isdigit() else 10**18, x))
col_totals = [sum(sample_counts[sid].get(tid, 0) for tid in sorted_tids) for sid in passed_ids]

with (down / "bracken_species_counts.tsv").open("w", newline="", encoding="utf-8") as cf, \
     (down / "bracken_species_relabund.tsv").open("w", newline="", encoding="utf-8") as rf:
    cw = csv.writer(cf, delimiter="\t", lineterminator="\n")
    rw = csv.writer(rf, delimiter="\t", lineterminator="\n")
    header = ["taxonomy_id", "species_name", *passed_ids]
    cw.writerow(header)
    rw.writerow(header)
    for tid in sorted_tids:
        name = sp_names[tid]
        c_vals = [sample_counts[sid].get(tid, 0) for sid in passed_ids]
        r_vals = [format(c / tot, ".12g") if tot > 0 else "0" for c, tot in zip(c_vals, col_totals)]
        cw.writerow([tid, name, *c_vals])
        rw.writerow([tid, name, *r_vals])

print(f"Rebuilt: samples={len(passed_ids)}, species={len(sorted_tids)}, total_cols={len(header)}")
PY

python3 - "$DOWN" <<'PY'
import csv
import sys
from pathlib import Path

down = Path(sys.argv[1])
qc = list(csv.DictReader((down / "qc_all_samples.tsv").open(newline="", encoding="utf-8"), delimiter="\t"))
passed_ids = [r["sample"] for r in qc if r["qc_pass"] == "True"]

for name in ("bracken_species_counts.tsv", "bracken_species_relabund.tsv"):
    with (down / name).open(newline="", encoding="utf-8") as f:
        r = csv.reader(f, delimiter="\t")
        hdr = next(r)
        rows = list(r)
    matched = len([c for c in hdr if c in set(passed_ids)])
    print(f"{name}: rows={len(rows)}, cols={len(hdr)}, matched_samples={matched} / {len(passed_ids)}")

with (down / "bracken_species_relabund.tsv").open(newline="", encoding="utf-8") as f:
    r = csv.reader(f, delimiter="\t")
    hdr = next(r)
    sample_start = next(i for i, c in enumerate(hdr) if c.startswith("SRS"))
    col_sums = [0.0] * (len(hdr) - sample_start)
    for row in r:
        for k, val in enumerate(row[sample_start:]):
            col_sums[k] += float(val)
print(f"Relabund col sum min={min(col_sums):.6f}, max={max(col_sums):.6f}")
PY
