#!/usr/bin/env python3
"""Normalize or filter bin FASTA files without changing contig IDs."""
import argparse
import csv
import gzip
from pathlib import Path


FASTA_SUFFIXES = (".fa", ".fna", ".fasta", ".fa.gz", ".fna.gz", ".fasta.gz")


def bin_name(path):
    return path.name.removesuffix(".gz").rsplit(".", 1)[0]


def normalize_bins(source, destination, extension, skip_empty=False, report=None, allow_empty=False):
    source, destination = Path(source), Path(destination)
    files = sorted(p for p in source.iterdir() if p.is_file() and p.name.endswith(FASTA_SUFFIXES))
    if not files:
        if not allow_empty:
            raise ValueError(f"No bin FASTA files in {source}")
        destination.mkdir(parents=True, exist_ok=True)
        if report:
            with Path(report).open("w", newline="") as handle:
                csv.writer(handle, delimiter="\t").writerow(["bin", "status", "contigs", "bases"])
        return
    destination.mkdir(parents=True, exist_ok=True)
    if any(destination.iterdir()):
        raise ValueError(f"Refusing to mix bins with existing files in {destination}")
    names = set()
    records = []
    for source_file in files:
        name = bin_name(source_file)
        if name in names:
            raise ValueError(f"Duplicate bin basename: {name}")
        names.add(name)
        opener = gzip.open if source_file.suffix == ".gz" else open
        count, bases = 0, 0
        seen_contigs = set()
        with opener(source_file, "rt") as src, (destination / f"{name}.{extension}").open("w") as dst:
            for line in src:
                if line.startswith(">"):
                    fields = line[1:].split()
                    if not fields or fields[0] in seen_contigs:
                        raise ValueError(f"Empty or duplicate contig ID in {source_file}: {line.strip()}")
                    seen_contigs.add(fields[0])
                    count += 1
                    dst.write(">" + fields[0] + "\n")
                elif line.strip():
                    if count == 0:
                        raise ValueError(f"Sequence before FASTA header in {source_file}")
                    bases += len(line.strip())
                    dst.write(line.strip() + "\n")
        if (not count or not bases) and skip_empty:
            (destination / f"{name}.{extension}").unlink()
            records.append((name, "empty_after_filtering", count, bases))
            continue
        if not count or not bases:
            raise ValueError(f"Empty FASTA bin: {source_file}")
        records.append((name, "retained", count, bases))
    if report:
        with Path(report).open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["bin", "status", "contigs", "bases"])
            writer.writerows(records)
    if not any(row[1] == "retained" for row in records) and not allow_empty:
        raise ValueError(f"No nonempty bins remain in {source}")


def quality_name(value):
    name = Path(str(value).strip()).name.removesuffix(".gz")
    for suffix in (".fa", ".fna", ".fasta"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return name


FILTER_COLUMNS = {
    "checkm2": ("Name", "Completeness", "Contamination"),
    "binette": ("name", "completeness", "contamination"),
}


def filter_bins(quality_report, source, destination, extension, min_completeness, max_contamination,
                report=None, report_format="checkm2", allow_empty=False):
    """Copy bins that pass completeness/contamination thresholds."""
    name_column, completeness_column, contamination_column = FILTER_COLUMNS[report_format]
    source, destination = Path(source), Path(destination)
    bins = {}
    for path in sorted(source.iterdir()):
        if path.is_file() and path.name.endswith(FASTA_SUFFIXES):
            name = bin_name(path)
            if name in bins:
                raise ValueError(f"Duplicate bin basename: {name}")
            bins[name] = path
    if not bins:
        raise ValueError(f"No bin FASTA files in {source}")
    destination.mkdir(parents=True, exist_ok=True)
    if any(destination.iterdir()):
        raise ValueError(f"Refusing to mix bins with existing files in {destination}")
    with Path(quality_report).open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        raise ValueError(f"Empty quality report: {quality_report}")
    if not {name_column, completeness_column, contamination_column}.issubset(rows[0]):
        raise ValueError(
            f"Quality report requires {name_column}, {completeness_column} and "
            f"{contamination_column} columns: {quality_report}"
        )
    records = []
    seen = set()
    retained = 0
    for row in rows:
        name = quality_name(row[name_column])
        path = bins.get(name)
        if path is None:
            raise ValueError(f"Quality report entry is missing from {source}: {row[name_column]}")
        seen.add(name)
        completeness = float(row[completeness_column])
        contamination = float(row[contamination_column])
        passed = completeness >= min_completeness and contamination <= max_contamination
        records.append((name, completeness, contamination, "retained" if passed else "removed"))
        if not passed:
            continue
        opener = gzip.open if path.suffix == ".gz" else open
        with opener(path, "rt") as src, (destination / f"{name}.{extension}").open("w") as dst:
            for line in src:
                dst.write(line)
        retained += 1
    unreported = set(bins) - seen
    if unreported:
        raise ValueError(f"Bins missing from quality report: {', '.join(sorted(unreported))}")
    if report:
        with Path(report).open("w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["bin", "completeness", "contamination", "status"])
            writer.writerows(records)
    if not retained and not allow_empty:
        raise ValueError(
            "No bins pass the final MAG quality thresholds "
            f"(completeness >= {min_completeness}, contamination <= {max_contamination})"
        )


def subset_quality(quality_report, genomes, output):
    """Keep quality rows for the genomes present in a directory."""
    stems = set()
    for path in sorted(Path(genomes).iterdir()):
        if path.is_file() and path.name.endswith(".fna"):
            stems.add(path.stem)
    if not stems:
        raise ValueError(f"No .fna genomes in {genomes}")
    with Path(quality_report).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        if "Name" not in fields:
            raise ValueError(f"Quality report requires a Name column: {quality_report}")
        rows = [row for row in reader if quality_name(row["Name"]) in stems]
    missing = stems - {quality_name(row["Name"]) for row in rows}
    if missing:
        raise ValueError(f"Genomes missing from quality report: {', '.join(sorted(missing))}")
    if not rows:
        raise ValueError(f"No matching genomes in quality report: {quality_report}")
    with Path(output).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    bins = commands.add_parser("normalize")
    bins.add_argument("source")
    bins.add_argument("destination")
    bins.add_argument("--extension", choices=("fa", "fna"), required=True)
    bins.add_argument("--skip-empty", action="store_true", help="Record and omit bins emptied by RefineM")
    bins.add_argument("--allow-empty", action="store_true", help="Write an empty result instead of failing")
    bins.add_argument("--report", help="Write a bin retention TSV")
    quality = commands.add_parser("filter-quality", help="Keep bins passing CheckM2 quality thresholds")
    quality.add_argument("quality_report")
    quality.add_argument("source")
    quality.add_argument("destination")
    quality.add_argument("--extension", choices=("fa", "fna"), required=True)
    quality.add_argument("--min-completeness", type=float, required=True)
    quality.add_argument("--max-contamination", type=float, required=True)
    quality.add_argument("--report-format", choices=("checkm2", "binette"), default="checkm2")
    quality.add_argument("--allow-empty", action="store_true", help="Write an empty result instead of failing")
    quality.add_argument("--report", help="Write a bin quality TSV")
    subset = commands.add_parser("subset-quality", help="Keep CheckM2 rows for genomes present in a directory")
    subset.add_argument("quality_report")
    subset.add_argument("genomes")
    subset.add_argument("output")
    args = parser.parse_args()
    if args.command == "normalize":
        normalize_bins(args.source, args.destination, args.extension, args.skip_empty, args.report, args.allow_empty)
    elif args.command == "filter-quality":
        filter_bins(args.quality_report, args.source, args.destination, args.extension,
                    args.min_completeness, args.max_contamination, args.report, args.report_format,
                    args.allow_empty)
    else:
        subset_quality(args.quality_report, args.genomes, args.output)


if __name__ == "__main__":
    main()
