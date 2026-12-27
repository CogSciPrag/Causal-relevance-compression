"""Search for items + small option sets (3-5 sentences) that separate CC-pMI from CC-power.

For an item p, two statements a, b are *robustly ordered* by a measure if the utility
difference has the same sign and is at least DELTA for every cost configuration
(c in COSTS, prevent_cost in PREVENT_COSTS). A pair is *discordant* if pMI and power
robustly order it in opposite directions. An option set T is scored by
  - its pMI-best and power-best options (each must robustly beat all others in T)
  - the number D of discordant pairs in T (higher = more diagnostic)
Candidate options are only statements that at least one of the two measures rates as
positively informative (raw info > 0), so that every option is a plausible description.

Usage: python subsets.py            (search; ~10 s)
       python subsets.py proposed   (tables for the proposed items and their mirrors)
"""
import sys
from itertools import combinations, product
from predictors import (statements, sentence, u_communicause_pmi, u_communicause_power,
                        u_cognicompress, u_communicause_cmi)
from search import canonical

GRID = [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95]
COSTS = [0.02, 0.05, 0.1, 0.2]
PREVENT_COSTS = [0.0, 0.1, 0.2]
CONFIGS = list(product(COSTS, PREVENT_COSTS))
DELTA = {"pMI": 0.1, "power": 0.1}
SIZES = (3, 4, 5)
POOL_MAX = 8


def utilities(p, case, prior="flat", **kw):
    """{measure: [[u per statement] per config]} plus raw (cost-free) information."""
    U = {"pMI": [], "power": []}
    for c, pc in CONFIGS:
        U["pMI"].append(u_communicause_pmi(p, c, case, prior=prior, prevent_cost=pc, **kw))
        U["power"].append(u_communicause_power(p, c, case, prevent_cost=pc, **kw))
    raw = {"pMI": u_communicause_pmi(p, 0, case, prior=prior, **kw),
           "power": u_communicause_power(p, 0, case, **kw)}
    return U, raw


def order(U, m, a, b):
    """+1 if a robustly better than b under measure m, -1 if robustly worse, else 0."""
    ds = [u[a] - u[b] for u in U[m]]
    if any(d != d for d in ds):   # nan
        return 0
    if min(ds) >= DELTA[m]:
        return 1
    if max(ds) <= -DELTA[m]:
        return -1
    return 0


def best_subset(p, case, prior="flat"):
    stmts = statements(case)
    U, raw = utilities(p, case, prior)
    pool = [i for i in range(len(stmts)) if raw["pMI"][i] > 0 or raw["power"][i] > 0]
    # keep the POOL_MAX statements that rank highest under either measure
    rank = {m: sorted(pool, key=lambda i: -raw[m][i]) for m in raw}
    pool = sorted(pool, key=lambda i: min(rank["pMI"].index(i), rank["power"].index(i)))[:POOL_MAX]
    best = None
    for k in SIZES:
        for T in combinations(pool, k):
            tops = {}
            for m in ("pMI", "power"):
                t = [a for a in T if all(order(U, m, a, b) == 1 for b in T if b != a)]
                if not t:
                    break
                tops[m] = t[0]
            if len(tops) < 2 or tops["pMI"] == tops["power"]:
                continue
            D = sum(order(U, "pMI", a, b) * order(U, "power", a, b) == -1
                    for a, b in combinations(T, 2))
            score = (D / (k * (k - 1) / 2), D)
            if best is None or score > best[0]:
                best = (score, T, tops)
    if best is None:
        return None
    (frac, D), T, tops = best
    return {"p": p, "case": case, "frac": frac, "D": D,
            "options": [stmts[i].label for i in T],
            "pMI_best": stmts[tops["pMI"]].label, "power_best": stmts[tops["power"]].label}


def search(case):
    seen, hits = set(), []
    for p in product(GRID, repeat=4):
        key = canonical(p, case)
        if key in seen:
            continue
        seen.add(key)
        r = best_subset(key, case)
        if r:
            hits.append(r)
    hits.sort(key=lambda r: (-r["frac"], -r["D"]))
    return hits


def best_name(label, case):
    return sentence(label, case) if label else "not robust"


def describe(r, cost=0.1, prevent_cost=0.1):
    """Print an option set with all four accounts' utilities at one cost setting."""
    case, p = r["case"], r["p"]
    labels = [s.label for s in statements(case, diagonals=True)]
    idx = [labels.index(l) for l in r["options"]]
    kw = dict(prevent_cost=prevent_cost, diagonals=True)
    us = {"pMI": u_communicause_pmi(p, cost, case, **kw),
          "power": u_communicause_power(p, cost, case, **kw),
          "pMI-lumped": u_communicause_pmi(p, cost, case, prior="lumped", **kw),
          "K&L": u_cognicompress(p, cost, case, **kw),
          "cMI": u_communicause_cmi(p, cost, case, **kw)}
    print(f"{case} p={p}  discordant pairs {r['D']} ({r['frac']:.0%})   "
          f"pMI-best: {best_name(r['pMI_best'], case)} | power-best: {best_name(r['power_best'], case)}")
    print(f"   {'option':<28}" + "".join(f"{n:>11}" for n in us))
    for i in idx:
        print(f"   {sentence(labels[i], case):<28}" + "".join(f"{us[n][i]:>11.3f}" for n in us))


def check_set(p, case, options, prior="flat"):
    """Evaluate a given option set: robust pMI-best / power-best (None if not robust), D."""
    labels = [s.label for s in statements(case, diagonals=True)]
    idx = [labels.index(o) for o in options]
    U, _ = utilities(p, case, prior, diagonals=True)
    tops = {}
    for m in ("pMI", "power"):
        t = [a for a in idx if all(order(U, m, a, b) == 1 for b in idx if b != a)]
        tops[m] = labels[t[0]] if t else None
    D = sum(order(U, "pMI", a, b) * order(U, "power", a, b) == -1 for a, b in combinations(idx, 2))
    return {"p": p, "case": case, "options": list(options), "D": D,
            "frac": D / (len(idx) * (len(idx) - 1) / 2),
            "pMI_best": tops["pMI"], "power_best": tops["power"]}


def mirror(p, options):
    """Mirror item p -> 1 - p with cause <-> prevent swapped (pMI and power are symmetric
    under this map, so predictions swap polarity)."""
    return (tuple(round(1 - x, 2) for x in p),
            [o[1:] if o.startswith("~") else "~" + o for o in options])


# proposed item set (see proposed-items-pMI-vs-power.md); each also used in mirrored form
PROPOSED = [
    ("1V-A", "1V", (0.4, 0.1, 0.1, 0.05), ["x1", "~x4", "x1|x2", "x1|x3"]),
    ("1V-B", "1V", (0.3, 0.2, 0.05, 0.05), ["x1|x2", "~x3|x4", "x1|x2|x3", "~x2|x3|x4"]),
    ("2V-A", "2V", (0.6, 0.3, 0.2, 0.05), ["x11|x21", "~x12&x22", "x11&x21", "~x12|x22"]),
    ("2V-B", "2V", (0.7, 0.1, 0.05, 0.7), ["x11|x22", "~x12&x21", "x12|x21", "x11&x21", "x11&x21|x12&x22"]),
]


def show_proposed():
    for name, case, p, opts in PROPOSED:
        for tag, (pp, oo) in (("", (p, opts)), (" (mirror)", mirror(p, opts))):
            r = check_set(pp, case, oo)
            print(f"### {name}{tag}")
            describe(r)
            print()


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "proposed":
        show_proposed()
        sys.exit()
    for case in ("1V", "2V"):
        hits = search(case)
        print(f"=== {case}: {len(hits)} items with a robust pMI/power split")
        for r in hits[:30]:
            print(f"{r['frac']:.2f} D={r['D']} {r['p']}  pMI:{r['pMI_best']:<10} power:{r['power_best']:<10} {r['options']}")
        print()
