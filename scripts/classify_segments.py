"""Count distinct samples per segment in small GFA 1.1 S/W examples."""
import argparse
import gzip
import re
from pathlib import Path

BASE = ("AP85-441", "KK3", "LA-Purple", "Np-X", "R570")
PANELS = {"pan1": (BASE, 4), "panc": (BASE + ("Eri_fulvus", "Eri_rufipilus"), 5)}
ALIASES = {"Np-XR": "Np-X", "LA-PurpleR": "LA-Purple"}


def category(count, size, cutoff):
    """Assign a disjoint label. Cumulative soft-core is reported separately."""
    if count == size:
        return "hard-core"
    if count >= cutoff:
        return "soft-only"
    return ("unobserved", "cloud")[count] if count < 2 else "shell"


def classify(lines, panel):
    """Parse in any record order and union visits across haplotypes and strands."""
    names, cutoff = PANELS[panel]
    lengths, visits, samples = {}, {}, set()
    for number, line in enumerate(lines, 1):
        fields = line.rstrip("\r\n").split("\t")
        error = f"Line {number}: "
        if fields[0] == "S":
            if len(fields) < 3 or not fields[1] or fields[1] in lengths:
                raise ValueError(error + "missing or repeated segment")
            _, node, seq, *tags = fields
            sizes = [int(t[5:]) for t in tags if t.startswith("LN:i:")]
            if seq == "*" and not sizes:
                raise ValueError(error + "missing LN:i length")
            length = sizes[0] if seq == "*" else len(seq)
            if length <= 0 or sizes and sizes != [length]:
                raise ValueError(error + "invalid or inconsistent length")
            lengths[node] = length
        elif fields[0] == "W":
            if len(fields) < 7 or not re.fullmatch(r"(?:[<>][^<>\s]+)+", fields[6]):
                raise ValueError(error + "invalid walk")
            sample = ALIASES.get(fields[1], fields[1])
            if sample not in names:
                raise ValueError(error + "unknown sample " + sample)
            samples.add(sample)
            for match in re.finditer(r"[<>]([^<>]+)", fields[6]):
                visits.setdefault(match[1], set()).add(sample)
    if samples != set(names):
        raise ValueError("Missing samples: " + ", ".join(sorted(set(names) - samples)))
    for node in visits:
        if node not in lengths:
            raise ValueError("Undefined segment " + node)
    yield ["segment", "bp", *names, "n", "class", "soft_inclusive"]
    for node, length in lengths.items():
        seen = visits.get(node, set())
        n = len(seen)
        yield [node, length, *(int(x in seen) for x in names), n,
               category(n, len(names), cutoff), int(n >= cutoff)]


def main():
    """Write a presence matrix to standard output."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gfa", type=Path, help="GFA text, optionally gzipped")
    parser.add_argument("--panel", required=True, choices=PANELS)
    args = parser.parse_args()
    reader = gzip.open if args.gfa.suffix == ".gz" else open
    try:
        with reader(args.gfa, "rt", encoding="utf-8") as stream:
            for row in classify(stream, args.panel):
                print(*row, sep="\t")
    except (OSError, EOFError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
