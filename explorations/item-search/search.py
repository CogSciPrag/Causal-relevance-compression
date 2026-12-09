"""Grid search for items on which the four accounts make categorically different predictions.

Categorical prediction of an account for an item = the set of statements with maximal
utility (ties kept, so K&L's indifference in the 1V case is a prediction of its own).
An item is robust if each account's argmax set is the same for every cost in COSTS.

Usage: python search.py   (prints candidate items for 1V and 2V)
"""
from itertools import product
from collections import Counter
from predictors import ACCOUNTS, statement_labels

GRID = [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95]
COSTS = [0.02, 0.05, 0.1, 0.2]
TOL = 1e-9


def argmax_set(u, labels):
    m = max(u)
    return tuple(l for l, x in zip(labels, u) if x >= m - TOL)


def best_sets(p, case, cost):
    labels = statement_labels(case)
    return {n: argmax_set(f(p, cost, case), labels) for n, f in ACCOUNTS.items()}


def robust_prediction(p, case):
    """Argmax sets per account if stable across COSTS, else None."""
    first = best_sets(p, case, COSTS[0])
    for c in COSTS[1:]:
        if best_sets(p, case, c) != first:
            return None
    return first


def canonical(p, case):
    """Representative under the item symmetries (relabelling cells)."""
    if case == "1V":
        return tuple(sorted(p, reverse=True))
    a, b, c, d = p   # cells: (x11,x21) (x11,x22) (x12,x21) (x12,x22)
    variants = [(a, b, c, d), (b, a, d, c), (c, d, a, b), (d, c, b, a),   # flip X2 / X1 levels
                (a, c, b, d), (c, a, d, b), (b, d, a, c), (d, b, c, a)]   # swap X1, X2
    return max(variants)


def search(case):
    seen, hits = set(), []
    for p in product(GRID, repeat=4):
        key = canonical(p, case)
        if key in seen:
            continue
        seen.add(key)
        pred = robust_prediction(key, case)
        if pred is None:
            continue
        n_distinct = len(set(pred.values()))
        hits.append((n_distinct, key, pred))
    return hits


def report(case, top=25):
    hits = search(case)
    print(f"=== {case}: {len(hits)} robust items; distinct-prediction counts:",
          dict(Counter(h[0] for h in hits)))
    hits.sort(key=lambda h: (-h[0], sum(abs(x - 0.5) for x in h[1]) * -1))
    for n, p, pred in hits[:top]:
        print(n, p, {k: "/".join(v) if len(v) < 5 else "ALL" for k, v in pred.items()})
    print()
    return hits


if __name__ == "__main__":
    report("1V")
    report("2V")
