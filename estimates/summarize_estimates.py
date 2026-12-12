#!/usr/bin/env python3
"""
Print Table 3 of the paper from the outputs out_A_<code>.txt and out_B_<code>.txt
written by run_estimates.sh.

- Estimate: mean of the Knuth estimates over all probes.
- dagger:   the largest and the smallest of the ten batch means differ by more
            than a factor of 2 (a few probes dominate the mean).
- Ratio:    estimate / actual number of calls, for the three complete searches.
"""
import os
import re

NAMES = {9: "(4,2,1)", 15: "(7)", 13: "(5,2)", 10: "(3,3,1)",
         14: "(4,3)", 12: "(3,2,2)", 8: "(2,2,2,1)", 0: "none"}
ACTUAL = {("A", 9): 48388599531, ("B", 9): 28478730115, ("B", 15): 488152567}


def parse(fn):
    t = open(fn).read()
    calls = float(re.search(r"calls: mean ([\d.e+-]+)", t).group(1))
    probes = int(re.search(r"probes (\d+)", t).group(1))
    batch = [float(x) for x in re.search(r"batch calls:(.*)", t).group(1).split()]
    return calls, probes, max(batch) / min(batch)


def main():
    rows = []
    for c in NAMES:
        row = [NAMES[c]]
        for alg in "AB":
            fn = "out_%s_%d.txt" % (alg, c)
            if not os.path.exists(fn):
                row += ["-", "-", "-"]
                continue
            calls, probes, spread = parse(fn)
            mark = " +" if spread > 2 else "  "
            row += ["%.1e%s" % (calls, mark), "%d" % probes, "%.2f" % spread]
            if (alg, c) in ACTUAL:
                print("ratio estimate/actual, %s %s: %.3f"
                      % (alg, NAMES[c], calls / ACTUAL[(alg, c)]))
        rows.append(row)
    print()
    print("%-10s | %-11s %8s %6s | %-11s %8s %6s"
          % ("forbidden", "A estimate", "probes", "spread", "B estimate", "probes", "spread"))
    for r in rows:
        print("%-10s | %-11s %8s %6s | %-11s %8s %6s" % tuple(r))
    print("\n+ : max/min of the ten batch means > 2 (marked with a dagger in the paper)")


if __name__ == "__main__":
    main()
