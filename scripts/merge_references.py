"""Recover Table 3 lengths from separate reference walks and paired intersections."""
import argparse
import csv
from contextlib import ExitStack


def merge(lengths, pairs):
    """Check each reference union by inclusion-exclusion before replacing aliases."""
    totals = {}
    for row in csv.DictReader(lengths, delimiter="\t"):
        name, bp = row["genotipo"], int(row["bases_distintas_no_grafo"])
        if not name or name in totals or bp < 0:
            raise ValueError("Invalid or repeated sample")
        totals[name] = bp
    pending = {"Np-X", "LA-Purple"}
    for row in csv.DictReader(pairs, delimiter="\t"):
        a, b = sorted((row["genotipo_A"], row["genotipo_B"]))
        if a not in ("Np-X", "LA-Purple") or b != a + "R":
            continue
        shared, union = int(row["bases_intersecao"]), int(row["bases_uniao"])
        if a not in pending or not 0 <= shared <= min(totals[a], totals[b]):
            raise ValueError("Invalid or duplicate intersection for " + a)
        if totals[a] + totals[b] - shared != union:
            raise ValueError("Inconsistent union for " + a)
        totals[a] = union
        del totals[b]
        pending.remove(a)
    if pending:
        raise ValueError("Missing reference pairs")
    return totals


def main():
    """Read two legacy reports and emit one row per biological sample."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("lengths", help="bases_por_genotipo TSV")
    parser.add_argument("pairs", help="jaccard_pares TSV")
    args = parser.parse_args()
    try:
        with ExitStack() as stack:
            result = merge(*(stack.enter_context(open(p, encoding="utf-8-sig"))
                             for p in (args.lengths, args.pairs)))
        print("sample\tbp")
        for sample, bp in sorted(result.items()):
            print(sample, bp, sep="\t")
    except (OSError, KeyError, TypeError, ValueError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
