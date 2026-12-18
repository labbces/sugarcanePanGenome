"""Compare distinct BP and CC identifiers in a cleaned thesis-style TSV."""
import argparse
import csv
import math
import re


def compare(stream):
    """Pool selected IDs by panel across genotypes and classes."""
    rows = csv.DictReader(stream, delimiter="\t")
    groups = {"Pan_1": set(), "Pan_C": set()}
    seen = set()
    if not {"Pan", "Ontologia", "GO.ID", "weightFisher"} <= set(rows.fieldnames or []):
        raise ValueError("Missing Pan, Ontologia, GO.ID or weightFisher")
    for line, row in enumerate(rows, 2):
        panel, domain, term, value = (row[k] or "" for k in
                                      ("Pan", "Ontologia", "GO.ID", "weightFisher"))
        if panel not in groups or domain not in ("BP", "CC", "MF") or not re.fullmatch("GO:[0-9]{7}", term):
            raise ValueError(f"Invalid group or GO ID at line {line}")
        if domain == "MF":
            continue
        seen.add(panel)
        bound = value.startswith("<")
        p = float(value[1:] if bound else value)
        if not math.isfinite(p) or not 0 <= p <= 1 or bound and not 0 < p <= 0.05:
            raise ValueError(f"Invalid or ambiguous p-value at line {line}")
        if bound or p < 0.05:
            groups[panel].add(term)
    if seen != set(groups):
        raise ValueError("Both panels need BP or CC observations")
    a, b = groups.values()
    return len(a & b), len(a - b), len(b - a), len(a | b)


def main():
    """Print intersection, differences and union."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", help="UTF-8 tab-separated export")
    args = parser.parse_args()
    try:
        with open(args.table, encoding="utf-8-sig", newline="") as stream:
            print("shared", "Pan_1_only", "Pan_C_only", "total", sep="\t")
            print(*compare(stream), sep="\t")
    except (OSError, ValueError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
