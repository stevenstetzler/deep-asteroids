"""Which circular root to keep: compare selection rules against the truth on the matched tracklets, by angle from
opposition. Raw (not debiased) distances."""
import csv
import gzip

import numpy as np

cat = list(csv.DictReader(gzip.open("catalog_distance.csv.gz", "rt")))
truth = {r["result_id"]: r for r in csv.DictReader(open("truth.csv"))}
rows = [(r, float(truth[r["result_id"]]["D_true"])) for r in cat
        if r["result_id"] in truth and truth[r["result_id"]]["D_true"] not in ("", "nan")]


def roots(r):
    return [tuple(map(float, x.split(":"))) for x in r["roots"].split(";")] if r["roots"] else []


RULES = {
    "lowest i": lambda s: min(s, key=lambda x: x[2]),
    "R nearest 2.7, i<40": lambda s: min([x for x in s if x[2] < 40] or s, key=lambda x: abs(np.log(x[1] / 2.7))),
    "largest D": lambda s: max(s, key=lambda x: x[0]),
    "lowest i of D>0.3": lambda s: min([x for x in s if x[0] > 0.3] or s, key=lambda x: x[2]),
    "oracle (nearest truth)": None,
}
PHI = [(0, 15), (15, 20), (20, 25), (25, 30), (30, 35), (35, 40), (40, 50)]
for src in ("mpchecker", "synthetic"):
    print(f"\n{src}: fraction within 25% of truth (no root counts as a miss) / median |err|; mean number of roots")
    print(f"{'rule':24s} " + " ".join(f"{f'{a}-{b}':>13s}" for a, b in PHI))
    sub = [(r, d) for r, d in rows if r["match_source"] == src]
    phi = np.array([abs(float(r["phi"])) for r, _ in sub])
    nroots = np.array([len(roots(r)) for r, _ in sub])
    print(f"{'n roots (mean)':24s} " + " ".join(f"{nroots[(phi >= a) & (phi < b)].mean():13.2f}" for a, b in PHI))
    for name, rule in RULES.items():
        ratio = []
        for r, d in sub:
            s = roots(r)
            if not s:
                ratio.append(np.nan)
                continue
            x = min(s, key=lambda x: abs(np.log(x[0] / d))) if rule is None else rule(s)
            ratio.append(x[0] / d)
        ratio = np.array(ratio)
        cells = []
        for a, b in PHI:
            m = (phi >= a) & (phi < b)
            e = np.abs(ratio[m] - 1)
            cells.append(f"{np.mean(e < 0.25):5.2f}/{np.nanmedian(e):6.2f}" if m.any() else " " * 13)
        print(f"{name:24s} " + " ".join(f"{c:>13s}" for c in cells))
