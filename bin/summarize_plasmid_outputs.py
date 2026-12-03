#!/usr/bin/env python3

import argparse
import csv
import json
from pathlib import Path


CSV_FIELDS = [
    "sample_id",
    "plasmid_count",
    "plasmid_id",
    "primary_cluster_id",
    "secondary_cluster_id",
    "mash_nearest_neighbor",
    "resistance_gene_ids",
    "plasmid_path",
    "resistance_gene_hits_json",
    "annotations_json",
]


def clean_value(value):
    """Normalize report values and treat common placeholders as missing."""
    value = (value or "").strip()
    return None if value in {"", "-", "NA", "N/A"} else value


def read_tsv(path):
    """Read a tab-separated report into a list of row dictionaries."""
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def parse_sample_path(value, option_name):
    """Parse and validate a SAMPLE_ID=PATH command-line value."""
    if "=" not in value:
        raise ValueError(f"{option_name} must be SAMPLE_ID=PATH: {value}")
    sample_id, path_text = value.split("=", 1)
    path = Path(path_text)
    if not sample_id or not path.is_file():
        raise ValueError(f"Invalid {option_name} input: {value}")
    return sample_id, path


def first_value(records, field):
    """Return the first non-empty normalized value for a field in report rows."""
    for record in records:
        value = clean_value(record.get(field))
        if value is not None:
            return value
    return None


def discover_outputs(outdir):
    """Find published reports, plasmid FASTAs, and Bakta GFFs under outdir."""
    if not outdir.is_dir():
        raise ValueError(f"Output directory not found: {outdir}")

    # Locate per-sample resistance reports; accept root-level reports as a fallback.
    sample_directories = sorted(path for path in outdir.iterdir() if path.is_dir())
    resistance_reports = sorted(
        path for sample_dir in sample_directories
        for path in sample_dir.glob("*_resistance_gene_report.tsv")
    )
    if not resistance_reports:
        resistance_reports = sorted(outdir.glob("*_resistance_gene_report.tsv"))
    if not resistance_reports:
        raise ValueError(f"No resistance gene reports found under: {outdir}")

    plasmid_inputs = []
    mobtyper_inputs = []
    annotation_inputs = []
    sample_ids = set()

    # Gather the files belonging to each published sample directory.
    for report_path in resistance_reports:
        if report_path.parent != outdir:
            sample_ids.add(report_path.parent.name)

    for sample_dir in sample_directories:
        sample_id = sample_dir.name
        plasmid_fastas = sorted(sample_dir.glob("*_plasmid_*.fasta"))
        mobtyper_reports = sorted(sample_dir.glob("*_mobtyper_plasmid_report.tsv"))
        gff_files = sorted(sample_dir.glob("*_bakta.gff"))

        if plasmid_fastas or mobtyper_reports or gff_files:
            sample_ids.add(sample_id)
        plasmid_inputs.extend((sample_id, path) for path in plasmid_fastas)
        mobtyper_inputs.extend((sample_id, path) for path in mobtyper_reports)

        for gff_path in gff_files:
            prefix = f"{sample_id}_"
            suffix = "_bakta.gff"
            if gff_path.name.startswith(prefix) and gff_path.name.endswith(suffix):
                plasmid_id = gff_path.name[len(prefix):-len(suffix)]
                annotation_inputs.append((sample_id, plasmid_id, "gff", gff_path))

    # Root-level reports can contain rows for multiple sample IDs.
    for report_path in resistance_reports:
        if report_path.parent == outdir:
            for row in read_tsv(report_path):
                sample_id = clean_value(row.get("sample_id"))
                if sample_id:
                    sample_ids.add(sample_id)

    return resistance_reports, sorted(sample_ids), plasmid_inputs, mobtyper_inputs, annotation_inputs


def build_summary(resistance_reports, sample_ids, plasmid_inputs, mobtyper_inputs, annotation_inputs):
    """Join published inputs into sample records with per-plasmid metadata."""
    if isinstance(resistance_reports, Path):
        resistance_reports = [resistance_reports]

    # Index inputs by the identifiers used to associate them with plasmids.
    plasmids_by_sample = {}
    for sample_id, fasta_path in plasmid_inputs:
        plasmids_by_sample.setdefault(sample_id, []).append(fasta_path)

    mobtyper_by_sample_and_cluster = {}
    for sample_id, report_path in mobtyper_inputs:
        cluster_records = mobtyper_by_sample_and_cluster.setdefault(sample_id, {})
        for row in read_tsv(report_path):
            cluster_id = clean_value(row.get("primary_cluster_id"))
            if cluster_id:
                cluster_records[cluster_id] = row

    annotations_by_sample_and_plasmid = {}
    for sample_id, plasmid_id, annotation_type, annotation_path in annotation_inputs:
        key = (sample_id, plasmid_id)
        annotations_by_sample_and_plasmid.setdefault(key, []).append({
            "type": annotation_type,
            "path": str(annotation_path.resolve()),
        })

    # Match resistance hits by sample and assembly filename.
    resistance_by_sample_and_file = {}
    resistance_rows = [
        row
        for resistance_report in resistance_reports
        for row in read_tsv(resistance_report)
    ]
    for row in resistance_rows:
        sample_id = clean_value(row.get("sample_id"))
        assembly_file = clean_value(row.get("assembly_file"))
        if not sample_id or not assembly_file:
            continue
        key = (sample_id, Path(assembly_file).name)
        resistance_by_sample_and_file.setdefault(key, []).append(row)

    # Include samples discovered from any input, even when they have no plasmid FASTAs.
    all_sample_ids = set(sample_ids)
    all_sample_ids.update(plasmids_by_sample)
    all_sample_ids.update(sample_id for sample_id, _ in mobtyper_inputs)
    all_sample_ids.update(sample_id for sample_id, _, _, _ in annotation_inputs)
    for row in resistance_rows:
        sample_id = clean_value(row.get("sample_id"))
        if sample_id:
            all_sample_ids.add(sample_id)

    samples = []
    for sample_id in sorted(all_sample_ids):
        mobtyper_by_cluster = mobtyper_by_sample_and_cluster.get(sample_id, {})
        plasmids = []

        # Assemble the requested characteristics for each plasmid FASTA.
        for fasta_path in sorted(plasmids_by_sample.get(sample_id, [])):
            prefix = f"{sample_id}_plasmid_"
            plasmid_id = fasta_path.stem[len(prefix):] if fasta_path.stem.startswith(prefix) else fasta_path.stem
            mobtyper_record = mobtyper_by_cluster.get(plasmid_id, {})
            resistance_hits = resistance_by_sample_and_file.get((sample_id, fasta_path.name), [])
            annotation_outputs = annotations_by_sample_and_plasmid.get((sample_id, plasmid_id), [])
            resistance_gene_ids = []
            for hit in resistance_hits:
                gene_id = clean_value(hit.get("resistance_gene_id"))
                if gene_id and gene_id not in resistance_gene_ids:
                    resistance_gene_ids.append(gene_id)

            plasmids.append({
                "plasmid_id": plasmid_id,
                "plasmid_path": str(fasta_path.resolve()),
                "primary_cluster_id": (
                    clean_value(mobtyper_record.get("primary_cluster_id"))
                    or first_value(resistance_hits, "mob_suite_primary_cluster_id")
                    or plasmid_id
                ),
                "secondary_cluster_id": (
                    clean_value(mobtyper_record.get("secondary_cluster_id"))
                    or first_value(resistance_hits, "mob_suite_secondary_cluster_id")
                ),
                "mash_nearest_neighbor": (
                    clean_value(mobtyper_record.get("mash_nearest_neighbor"))
                    or first_value(resistance_hits, "mash_nearest_neighbor")
                ),
                "resistance_gene_ids": resistance_gene_ids,
                "resistance_gene_hits": resistance_hits,
                "annotations_gff_path": next(
                    (output["path"] for output in annotation_outputs
                     if output["type"].lower().endswith("gff")),
                    None,
                ),
                "annotations": annotation_outputs,
            })

        samples.append({
            "sample_id": sample_id,
            "plasmid_count": len(plasmids),
            "plasmids": plasmids,
        })

    return {"samples": samples}


def write_outputs(summary, csv_path, json_path):
    """Write the concise sample/plasmid JSON and the detailed tabular CSV."""
    # Keep JSON focused on sample and plasmid characteristics, excluding input provenance
    # and detailed resistance-hit rows that remain available in the CSV.
    json_summary = {
        "samples": [
            {
                "sample_id": sample["sample_id"],
                "plasmid_count": sample["plasmid_count"],
                "plasmids": [
                    {
                        field: plasmid[field]
                        for field in (
                            "plasmid_id",
                            "plasmid_path",
                            "primary_cluster_id",
                            "secondary_cluster_id",
                            "mash_nearest_neighbor",
                            "resistance_gene_ids",
                            "annotations_gff_path",
                        )
                    }
                    for plasmid in sample["plasmids"]
                ],
            }
            for sample in summary["samples"]
        ]
    }
    with json_path.open("w", encoding="utf-8") as handle:
        json.dump(json_summary, handle, indent=2, ensure_ascii=False)
        handle.write("\n")

    # Emit one CSV row per plasmid, or one empty-plasmid row for samples with none.
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=CSV_FIELDS)
        writer.writeheader()
        for sample in summary["samples"]:
            plasmids = sample["plasmids"] or [None]
            for plasmid in plasmids:
                writer.writerow({
                    "sample_id": sample["sample_id"],
                    "plasmid_count": sample["plasmid_count"],
                    "plasmid_id": plasmid["plasmid_id"] if plasmid else "",
                    "primary_cluster_id": plasmid["primary_cluster_id"] if plasmid else "",
                    "secondary_cluster_id": plasmid["secondary_cluster_id"] or "" if plasmid else "",
                    "mash_nearest_neighbor": plasmid["mash_nearest_neighbor"] or "" if plasmid else "",
                    "resistance_gene_ids": json.dumps(plasmid["resistance_gene_ids"]) if plasmid else "[]",
                    "plasmid_path": plasmid["plasmid_path"] if plasmid else "",
                    "resistance_gene_hits_json": json.dumps(plasmid["resistance_gene_hits"], ensure_ascii=False) if plasmid else "[]",
                    "annotations_json": json.dumps(plasmid["annotations"], ensure_ascii=False) if plasmid else "[]",
                })


def parse_args():
    """Define options for output-directory discovery and explicit input mode."""
    parser = argparse.ArgumentParser(
        description="Build plasmid summaries from published pipeline outputs or explicit inputs."
    )
    parser.add_argument("--outdir", type=Path,
                        help="Published pipeline output directory; discover all sample outputs under it.")
    parser.add_argument("--resistance-report", type=Path,
                        help="Resistance gene report for explicit-input mode.")
    parser.add_argument("--sample-id", action="append", default=[],
                        help="Sample ID to include, including samples with no plasmid FASTAs.")
    parser.add_argument("--plasmid-fasta", action="append", default=[], metavar="SAMPLE_ID=PATH",
                        help="Plasmid FASTA input; repeat for each plasmid.")
    parser.add_argument("--mobtyper-report", action="append", default=[], metavar="SAMPLE_ID=PATH",
                        help="Per-sample MobTyper plasmid report; repeat for each sample.")
    parser.add_argument("--annotation-file", action="append", default=[], nargs=4,
                        metavar=("SAMPLE_ID", "PLASMID_ID", "TYPE", "PATH"),
                        help="Annotation output associated with a plasmid; repeat as needed.")
    parser.add_argument("--csv-out", type=Path, default=Path("plasmid_summary.csv"))
    parser.add_argument("--json-out", type=Path, default=Path("plasmid_summary.json"))
    return parser.parse_args()


def main():
    """Select an input mode, build both summaries, and report output locations."""
    args = parse_args()
    explicit_inputs = (
        args.resistance_report or args.sample_id or args.plasmid_fasta
        or args.mobtyper_report or args.annotation_file
    )
    # Discover published files in --outdir mode, or validate individually supplied files.
    if args.outdir:
        if explicit_inputs:
            raise SystemExit("Use either --outdir or explicit input options, not both.")
        try:
            resistance_reports, sample_ids, plasmid_inputs, mobtyper_inputs, annotation_inputs = discover_outputs(args.outdir)
        except ValueError as error:
            raise SystemExit(str(error))
    else:
        if not args.resistance_report:
            raise SystemExit("--resistance-report is required unless --outdir is used.")
        if not args.resistance_report.is_file():
            raise SystemExit(f"Resistance report not found: {args.resistance_report}")

        try:
            resistance_reports = [args.resistance_report]
            sample_ids = args.sample_id
            plasmid_inputs = [parse_sample_path(value, "--plasmid-fasta") for value in args.plasmid_fasta]
            mobtyper_inputs = [parse_sample_path(value, "--mobtyper-report") for value in args.mobtyper_report]
            annotation_inputs = []
            for sample_id, plasmid_id, annotation_type, path_text in args.annotation_file:
                path = Path(path_text)
                if not path.is_file():
                    raise ValueError(f"Annotation file not found: {path}")
                annotation_inputs.append((sample_id, plasmid_id, annotation_type, path))
        except ValueError as error:
            raise SystemExit(str(error))

    summary = build_summary(
        resistance_reports,
        sample_ids,
        plasmid_inputs,
        mobtyper_inputs,
        annotation_inputs,
    )
    write_outputs(summary, args.csv_out, args.json_out)
    sample_count = len(summary["samples"])
    plasmid_count = sum(sample["plasmid_count"] for sample in summary["samples"])
    print(f"Wrote {sample_count} samples and {plasmid_count} plasmids to:")
    print(f"  {args.csv_out}")
    print(f"  {args.json_out}")


if __name__ == "__main__":
    main()