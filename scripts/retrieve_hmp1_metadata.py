#!/usr/bin/env python3
"""Fill datasets/hmp1 from public NCBI records for the exotic-002 QC samples.

The cluster files all_SRR.list and manifest_all.tsv were not deposited with the
pipeline scripts. This script records BioSample attributes and the public WGS
runs from the HMP production BioProject PRJNA48479 for the SRS accessions in
the QC table. Other public WGS projects that mention those accessions are named
on the sample row and are not written as runs. It does not invent visit
numbers, file checksums, or KrakenUniq database versions.
"""
import csv
import json
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
QC = ROOT / "releases" / "hmp1" / "exotic-002" / "qc_all_samples.tsv"
DATASET = ROOT / "datasets" / "hmp1"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
RETRIEVED = "2026-12-01"


def ncbi(endpoint, params):
    data = urllib.parse.urlencode(params).encode()
    request = urllib.request.Request(
        EUTILS + endpoint,
        data=data,
        headers={"User-Agent": "exotic-context"},
    )
    delay = 1.0
    for attempt in range(6):
        try:
            with urllib.request.urlopen(request, timeout=180) as response:
                payload = response.read()
            time.sleep(0.4)
            return payload
        except urllib.error.HTTPError as error:
            if error.code not in {429, 500, 502, 503} or attempt == 5:
                raise
            time.sleep(delay)
            delay *= 2
    raise RuntimeError(endpoint)


def chunks(items, size):
    for start in range(0, len(items), size):
        yield items[start:start + size]


def esearch_uids(accessions):
    found = []
    for group in chunks(accessions, 40):
        term = "(" + " OR ".join(f"{acc}[Accession]" for acc in group) + ") AND WGS[Strategy]"
        start = 0
        while True:
            payload = json.loads(ncbi("esearch.fcgi", {
                "db": "sra",
                "term": term,
                "retmode": "json",
                "retmax": 10000,
                "retstart": start,
            }))
            result = payload["esearchresult"]
            found.extend(result["idlist"])
            count = int(result["count"])
            start += len(result["idlist"])
            if start >= count or not result["idlist"]:
                break
        print(f"searched {len(group)} accessions; uids so far {len(found)}", flush=True)
    return list(dict.fromkeys(found))


def fetch_runinfo(uids):
    rows = []
    header = None
    for group in chunks(uids, 50):
        text = ncbi("efetch.fcgi", {
            "db": "sra",
            "id": ",".join(group),
            "rettype": "runinfo",
            "retmode": "text",
        }).decode("utf-8", errors="replace")
        reader = csv.DictReader(text.splitlines())
        if header is None:
            header = reader.fieldnames
        rows.extend(reader)
        print(f"runinfo rows {len(rows)}", flush=True)
    return rows


def fetch_biosamples(accessions):
    attributes = {}
    for group in chunks(accessions, 80):
        xml = ncbi("efetch.fcgi", {
            "db": "biosample",
            "id": ",".join(group),
            "rettype": "xml",
        })
        root = ET.fromstring(xml)
        for sample in root.iter("BioSample"):
            acc = sample.attrib.get("accession")
            values = {}
            for attr in sample.iter("Attribute"):
                name = attr.attrib.get("attribute_name", "").strip().lower()
                values[name] = (attr.text or "").strip()
            attributes[acc] = values
        print(f"biosamples {len(attributes)}", flush=True)
    return attributes


def value(text):
    text = (text or "").strip()
    return text if text else "unknown"


def main():
    with QC.open(newline="", encoding="utf-8") as handle:
        qc_rows = list(csv.DictReader(handle, delimiter="\t"))
    wanted = [row["sample"] for row in qc_rows]
    wanted_set = set(wanted)
    print(f"qc samples {len(wanted)}", flush=True)

    uids = esearch_uids(wanted)
    runinfo = fetch_runinfo(uids)
    wgs = []
    seen_runs = set()
    for row in runinfo:
        sample = row.get("Sample", "")
        strategy = row.get("LibraryStrategy", "")
        run = row.get("Run", "")
        if sample not in wanted_set or strategy != "WGS" or not run or run in seen_runs:
            continue
        seen_runs.add(run)
        wgs.append(row)
    print(f"wgs runs for qc samples {len(wgs)}", flush=True)

    biosample_ids = sorted({row["BioSample"] for row in wgs if row.get("BioSample")})
    attributes = fetch_biosamples(biosample_ids) if biosample_ids else {}

    primary_project = "PRJNA48479"
    by_sample = defaultdict(list)
    other_projects = defaultdict(set)
    for row in wgs:
        if row.get("BioProject") == primary_project:
            by_sample[row["Sample"]].append(row)
        elif row.get("BioProject"):
            other_projects[row["Sample"]].add(row["BioProject"])

    def choose_biosample(sample):
        counts = defaultdict(int)
        for row in by_sample[sample]:
            if row.get("BioSample"):
                counts[row["BioSample"]] += 1
        if not counts:
            return "unknown", {}
        best = sorted(counts, key=lambda acc: (-counts[acc], acc))[0]
        return best, attributes.get(best, {})

    sample_fields = [
        "sample_id", "source_sample_id", "subject_id", "body_site", "collection_time",
        "study_group", "pipeline_site", "visit", "host_sex", "biosample_id",
        "gap_subject_id", "submitted_sample_id", "bioprojects", "other_wgs_bioprojects", "qc_pass",
        "exclude_reason", "matrix_column", "total_reads", "bracken_species_reads",
        "n_species",
    ]
    samples = []
    site_pairs = defaultdict(int)
    visit_names = set()
    missing_runs = []
    for qc in qc_rows:
        biosample, attr = choose_biosample(qc["sample"])
        for key in attr:
            if "visit" in key:
                visit_names.add(key)
        visit = next((attr[key] for key in attr if "visit" in key and attr[key]), "")
        isolation = attr.get("isolation_source", "")
        projects = sorted({row["BioProject"] for row in by_sample[qc["sample"]] if row.get("BioProject")})
        others = sorted(other_projects[qc["sample"]])
        if not by_sample[qc["sample"]]:
            missing_runs.append(qc["sample"])
        site_pairs[(qc["site"], isolation or "unknown")] += 1
        samples.append({
            "sample_id": qc["sample"],
            "source_sample_id": qc["sample"],
            "subject_id": value(attr.get("submitted subject id")),
            "body_site": value(isolation),
            "collection_time": "unknown",
            "study_group": value(attr.get("study design")),
            "pipeline_site": qc["site"],
            "visit": value(visit),
            "host_sex": value(attr.get("host_sex")),
            "biosample_id": biosample,
            "gap_subject_id": value(attr.get("gap_subject_id")),
            "submitted_sample_id": value(attr.get("submitted sample id")),
            "bioprojects": ";".join(projects) if projects else "unknown",
            "other_wgs_bioprojects": ";".join(others) if others else "unknown",
            "qc_pass": qc["qc_pass"],
            "exclude_reason": value(qc["exclude_reason"]),
            "matrix_column": "yes" if qc["qc_pass"] == "True" else "no",
            "total_reads": qc["total_reads"],
            "bracken_species_reads": qc["bracken_species_reads"],
            "n_species": qc["n_species"],
        })

    run_fields = [
        "run_id", "sample_id", "source_run_id", "layout", "read_1_url", "read_1_sha256",
        "read_2_url", "read_2_sha256", "bioproject", "sra_study", "experiment",
        "library_strategy", "library_source", "library_layout", "biosample_id",
    ]
    sample_order = {sample: index for index, sample in enumerate(wanted)}
    primary_runs = [row for row in wgs if row.get("BioProject") == primary_project]
    primary_runs.sort(key=lambda row: (sample_order[row["Sample"]], row["Run"]))
    runs = []
    for row in primary_runs:
        layout_name = (row.get("LibraryLayout") or "").upper()
        if layout_name == "PAIRED":
            layout = "paired_archive"
        elif layout_name == "SINGLE":
            layout = "single"
        else:
            raise SystemExit(f"unexpected library layout for {row['Run']}: {layout_name}")
        url = (row.get("download_path") or "").strip() or "unknown"
        runs.append({
            "run_id": row["Run"],
            "sample_id": row["Sample"],
            "source_run_id": row["Run"],
            "layout": layout,
            "read_1_url": url,
            "read_1_sha256": "unknown",
            "read_2_url": "unknown",
            "read_2_sha256": "unknown",
            "bioproject": value(row.get("BioProject")),
            "sra_study": value(row.get("SRAStudy")),
            "experiment": value(row.get("Experiment")),
            "library_strategy": value(row.get("LibraryStrategy")),
            "library_source": value(row.get("LibrarySource")),
            "library_layout": value(row.get("LibraryLayout")),
            "biosample_id": value(row.get("BioSample")),
        })

    mapping = [
        ["SRS sample accession in qc_all_samples.tsv sample", "sample_id", "copied", "SRA sample accession", "none", "Same identifier as the species-matrix column"],
        ["SRS sample accession", "source_sample_id", "copied", "SRA sample accession", "none", "Original accession is retained unchanged"],
        ["BioSample submitted subject id", "subject_id", "copied from the public BioSample", "HMP submitted subject identifier", "unknown", "Links samples from one person across body sites. This is not the dbGaP subject id."],
        ["BioSample gap_subject_id", "gap_subject_id", "copied", "dbGaP subject identifier", "unknown", "Present so the public subject id is not confused with the dbGaP id"],
        ["BioSample isolation_source", "body_site", "copied", "body site as submitted", "unknown", "HMP label from BioSample, retrieved " + RETRIEVED],
        ["qc_all_samples.tsv site", "pipeline_site", "copied", "pipeline body-site label", "none", "Label used by hmp_1939_pipeline_scripts. See site rows below."],
        ["collection time", "collection_time", "not present in the retrieved BioSample attributes", "ISO 8601 timestamp", "unknown", "No collection timestamp was available"],
        ["visit", "visit", "not present in the retrieved BioSample attributes" if not visit_names else "copied from " + ",".join(sorted(visit_names)), "study visit", "unknown", "Visit was not invented from the sample number"],
        ["BioSample study design", "study_group", "copied", "study design", "unknown", ""],
        ["BioSample host_sex", "host_sex", "copied", "sex", "unknown", ""],
        ["BioSample accession", "biosample_id", "copied from the WGS run selected for that sample", "BioSample accession", "unknown", ""],
        ["BioSample submitted sample id", "submitted_sample_id", "copied", "repository sample id", "unknown", ""],
        ["SRA BioProject PRJNA48479", "bioprojects", "HMP metagenomic WGS production phase", "BioProject accession", "unknown", "Runs from this project are the rows in runs.tsv"],
        ["Other SRA BioProjects returned with the same SRS accession", "other_wgs_bioprojects", "accessions other than PRJNA48479, joined with semicolons", "BioProject accession", "unknown", "Not written to runs.tsv. These are not confirmed pipeline inputs."],
        ["qc_all_samples.tsv qc_pass", "qc_pass", "copied", "True or False", "none", "True samples are the species-matrix columns"],
        ["qc_all_samples.tsv exclude_reason", "exclude_reason", "copied; blank becomes unknown", "pipeline exclusion code", "unknown", ""],
        ["qc_pass", "matrix_column", "yes when qc_pass is True, otherwise no", "presence in the species matrix", "none", "Matrix columns follow samples.tsv order among yes rows"],
        ["qc_all_samples.tsv total_reads", "total_reads", "copied", "reads", "none", ""],
        ["qc_all_samples.tsv bracken_species_reads", "bracken_species_reads", "copied", "Bracken species reads", "none", ""],
        ["qc_all_samples.tsv n_species", "n_species", "copied", "species count", "none", ""],
        ["SRA Run", "run_id", "copied", "SRA run accession", "none", "WGS runs only. Amplicon runs are omitted."],
        ["SRA Run", "source_run_id", "copied", "SRA run accession", "none", ""],
        ["SRA LibraryLayout", "layout", "PAIRED becomes paired_archive; SINGLE becomes single", "file structure", "none", "paired_archive: both mates are in the one URL in read_1_url"],
        ["SRA download_path", "read_1_url", "copied when present", "URL of the SRA archive", "unknown", "SHA-256 was not in the run table; both checksum columns are unknown"],
        ["read 2", "read_2_url", "set to unknown", "none", "unknown", "No separate read-2 file is published for these archives"],
    ]
    for (pipeline_site, body_site), count in sorted(site_pairs.items()):
        mapping.append([
            pipeline_site,
            "body_site",
            f"observed with BioSample isolation_source {body_site}",
            "body site",
            "unknown" if body_site == "unknown" else "none",
            f"{count} samples",
        ])

    def write(path, fields, rows):
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)

    write(DATASET / "samples.tsv", sample_fields, samples)
    write(DATASET / "runs.tsv", run_fields, runs)
    write(
        DATASET / "metadata_mapping.tsv",
        ["source_field", "standard_field", "transformation", "units", "missing_values", "notes"],
        [dict(zip(["source_field", "standard_field", "transformation", "units", "missing_values", "notes"], row)) for row in mapping],
    )

    projects = sorted({row["bioproject"] for row in runs})
    sources = sorted({row["library_source"] for row in runs})
    print("projects", projects)
    print("library_source", sources)
    print("samples", len(samples), "runs", len(runs), "missing_run_samples", len(missing_runs))
    print("subjects", len({row["subject_id"] for row in samples if row["subject_id"] != "unknown"}))
    print("unknown_subject", sum(row["subject_id"] == "unknown" for row in samples))
    print("unknown_body_site", sum(row["body_site"] == "unknown" for row in samples))
    print("visit_attributes", sorted(visit_names))
    print("site_pairs")
    for pair, count in sorted(site_pairs.items()):
        print(f"{count}\t{pair[0]}\t{pair[1]}")
    if missing_runs:
        print("missing", ",".join(missing_runs[:20]))


if __name__ == "__main__":
    main()
