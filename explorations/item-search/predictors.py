"""Utility predictions of four accounts for the causal-talk experiment.

Formalizes Section 2 of
writing/03-paper-experimental-comparison-cognitiveVScommunicative-compression/causal-talk-compression.tex

An item is a quadruple p = (p1, p2, p3, p4) with p_i = P(Y=1 | do(cell_i)), and
(optionally) intervention priors q = (q1, ..., q4), uniform by default.

Cell order (as in the paper's Tables 1 and 2):
  two-variable case ("2V"):  0: X1=x11 & X2=x21   (warm & humid)
                             1: X1=x11 & X2=x22   (warm & dry)
                             2: X1=x12 & X2=x21   (cold & humid)
                             3: X1=x12 & X2=x22   (cold & dry)
  one-variable case ("1V"):  0..3: X = x1..x4     (rice, wheat, oats, barley)

Every description "S causes / prevents Y=1" picks out a subset S of the four cells:
  2V: one-variable (1 atom)   -> X1- or X2-halves         e.g. x11       "warm"
      two-variable (2 atoms)  -> singletons (conjunction)  e.g. x11&x21   "warm, humid"
      three-variable (2 atoms)-> triples (disjunction)     e.g. x11|x21   "warm or humid"
  1V: one / two / three values (1 / 2 / 3 atoms) -> singletons / pairs / triples
Each comes as a 'cause' and a 'prevent' variant (label prefixed with "~" for prevent).

Accounts (each returns one utility per statement, in the order of `statements(case)`):
  u_cognicompress      K&L: cMI of the mental model the statement triggers, minus model cost
  u_communicause_cmi   binary partition S vs. not-S: cMI, minus linguistic cost
  u_communicause_pmi   binary partition: pMI(S; Y=1) for cause, pMI(S; Y=0) for prevent
  u_communicause_power binary partition: Cheng's generative power for cause,
                       preventive power (P(Y=1|not S) - P(Y=1|S)) / P(Y=1|not S) for prevent

Cost conventions:
  CogniCompress:  cost * (number of cause variables in the mental model - 1)
                  -> 2V full model: cost; 2V pruned model: 0; 1V full model: 0.
                  Disjunctions mention both variables -> full model. 'prevent' triggers
                  the same model as 'cause' and carries no extra cost (no linguistic costs).
  CommuniCause:   cost * (number of atoms - 1) + prevent_cost * [statement uses 'prevent']
                  -> 2V: one-variable 0, conjunction cost, disjunction cost; 1V: 0, cost, 2*cost
Only differences within an item matter, so the offsets are arbitrary.

Pure standard library (no numpy needed).
"""
from collections import namedtuple
from itertools import combinations
import math

Statement = namedtuple("Statement", ["label", "cells", "n_atoms", "kl_model", "polarity"])
# kl_model: "full", or ("prune", partition) where partition = (cells_of_level_1, cells_of_level_2)
# polarity: "cause" or "prevent"

X1_PARTITION = ((0, 1), (2, 3))   # warm vs cold
X2_PARTITION = ((0, 2), (1, 3))   # humid vs dry

LABELS_2V = {0: "x11&x21", 1: "x11&x22", 2: "x12&x21", 3: "x12&x22"}
LABELS_1V = {0: "x1", 1: "x2", 2: "x3", 3: "x4"}
WORDS_2V = {"x11": "warm", "x12": "cold", "x21": "humid", "x22": "dry"}
WORDS_1V = {"x1": "rice", "x2": "wheat", "x3": "oats", "x4": "barley"}


def _cause_statements(case, disjunctions, diagonals):
    if case == "2V":
        out = [
            Statement("x11", frozenset(X1_PARTITION[0]), 1, ("prune", X1_PARTITION), "cause"),
            Statement("x12", frozenset(X1_PARTITION[1]), 1, ("prune", X1_PARTITION), "cause"),
            Statement("x21", frozenset(X2_PARTITION[0]), 1, ("prune", X2_PARTITION), "cause"),
            Statement("x22", frozenset(X2_PARTITION[1]), 1, ("prune", X2_PARTITION), "cause"),
        ]
        out += [Statement(LABELS_2V[i], frozenset([i]), 2, "full", "cause") for i in range(4)]
        if disjunctions:
            # a | b covers every cell except the one with neither a nor b
            for i, lab in LABELS_2V.items():
                a, b = lab.split("&")
                out.append(Statement(f"{a}|{b}", frozenset(set(range(4)) - {3 - i}), 2, "full", "cause"))
        if diagonals:
            # (a & b) | (c & d): the two diagonals of the 2x2 table, four atoms
            for i, j in ((0, 3), (1, 2)):
                out.append(Statement(f"{LABELS_2V[i]}|{LABELS_2V[j]}", frozenset([i, j]), 4, "full", "cause"))
        return out
    if case == "1V":
        out = []
        for k in (1, 2, 3):
            for S in combinations(range(4), k):
                label = "|".join(LABELS_1V[i] for i in S)
                out.append(Statement(label, frozenset(S), k, "full", "cause"))
        return out
    raise ValueError("case must be '2V' or '1V'")


def statements(case, disjunctions=True, prevent=True, diagonals=False):
    """Candidate descriptions for a case ('2V' or '1V'), in fixed order: all 'cause'
    statements, then (if prevent) the same statements with 'prevent'. diagonals adds the
    two 2V statements of the form (a & b) | (c & d)."""
    out = _cause_statements(case, disjunctions, diagonals)
    if prevent:
        out += [s._replace(label="~" + s.label, polarity="prevent") for s in out]
    return out


def statement_labels(case, **kw):
    return [s.label for s in statements(case, **kw)]


def sentence(label, case):
    """Short English rendering of a label, e.g. '~x12&x22' -> 'cold, dry prevents'."""
    verb = "prevents" if label.startswith("~") else "causes"
    words = WORDS_2V if case == "2V" else WORDS_1V
    core = label.lstrip("~")
    if "&" in core:   # conjunction, or a disjunction of conjunctions
        txt = " or ".join(", ".join(words[a] for a in c.split("&")) for c in core.split("|"))
    else:
        parts = [words[a] for a in core.split("|")]
        txt = parts[0] if len(parts) == 1 else ", ".join(parts[:-1]) + " or " + parts[-1]
    return f"{txt} {verb}"


# ---------------------------------------------------------------- basic measures

def _check(p, q):
    if len(p) != 4 or any(not 0 <= x <= 1 for x in p):
        raise ValueError("p must be four probabilities")
    q = [0.25] * 4 if q is None else list(q)
    if len(q) != 4 or any(x <= 0 for x in q) or abs(sum(q) - 1) > 1e-9:
        raise ValueError("q must be four positive numbers summing to 1")
    return list(p), q


def _log(x, base):
    return math.log(x) / math.log(base)


def cmi(Q, P, base=2):
    """Causal mutual information for a model with intervention priors Q and effects P(Y=1|do(x)).

    cMI = sum_{x,y} Q(x) P(y|do(x)) log P(y|do(x)) / P(y),  P(y) = sum_x Q(x) P(y|do(x)).
    """
    py1 = sum(qx * px for qx, px in zip(Q, P))
    total = 0.0
    for qx, px in zip(Q, P):
        for pyx, py in ((px, py1), (1 - px, 1 - py1)):
            if qx > 0 and pyx > 0:
                total += qx * pyx * _log(pyx / py, base)
    return total


def pmi(Q_S, p_S, p_notS, base=2):
    """Pointwise causal mutual information pMI(X in S; Y=1) = log P(Y=1|do(S)) / P(Y=1).
    For pMI(X in S; Y=0), pass 1 - p_S and 1 - p_notS."""
    py1 = Q_S * p_S + (1 - Q_S) * p_notS
    if py1 == 0:
        return float("nan")
    if p_S == 0:
        return float("-inf")
    return _log(p_S / py1, base)


def causal_power(p_S, p_notS):
    """Cheng's (generative) causal power (P(Y=1|S) - P(Y=1|not S)) / P(Y=0|not S)."""
    if p_notS == 1:
        return float("nan")
    return (p_S - p_notS) / (1 - p_notS)


def preventive_power(p_S, p_notS):
    """Cheng's preventive causal power (P(Y=1|not S) - P(Y=1|S)) / P(Y=1|not S)."""
    if p_notS == 0:
        return float("nan")
    return (p_notS - p_S) / p_notS


def lump(p, q, cells):
    """Prior mass and prior-weighted average effect of a set of cells."""
    mass = sum(q[i] for i in cells)
    return mass, sum(q[i] * p[i] for i in cells) / mass


def binary_model(p, q, S, prior="flat"):
    """Binary ad hoc model X^{|S}: (Q_S, p_S, p_notS).

    Effects are prior-weighted averages from the full model. Priors over {S, not-S}
    are flat (paper default) or lumped (summed full-model priors).
    """
    notS = [i for i in range(4) if i not in S]
    mass_S, p_S = lump(p, q, S)
    _, p_notS = lump(p, q, notS)
    if prior == "flat":
        Q_S = 0.5
    elif prior == "lumped":
        Q_S = mass_S
    else:
        raise ValueError("prior must be 'flat' or 'lumped'")
    return Q_S, p_S, p_notS


# ---------------------------------------------------------------- the four accounts

def u_cognicompress(p, cost, case, q=None, base=2, prevent_cost=0.0, **kw):
    """K&L's cognitive compression account: cMI(M^cog_S) - c_M. ('prevent' = 'cause'.)"""
    p, q = _check(p, q)
    out = []
    for s in statements(case, **kw):
        if s.kl_model == "full":
            info = cmi(q, p, base)
            n_vars = 2 if case == "2V" else 1
        else:
            levels = s.kl_model[1]
            lumped = [lump(p, q, cells) for cells in levels]
            info = cmi([m for m, _ in lumped], [e for _, e in lumped], base)
            n_vars = 1
        out.append(info - cost * (n_vars - 1))
    return out


def _communicause(measure, p, cost, case, q, prior, base, prevent_cost, **kw):
    p, q = _check(p, q)
    out = []
    for s in statements(case, **kw):
        Q_S, p_S, p_notS = binary_model(p, q, s.cells, prior)
        prev = s.polarity == "prevent"
        if measure == "cmi":
            info = cmi([Q_S, 1 - Q_S], [p_S, p_notS], base)
        elif measure == "pmi":
            info = pmi(Q_S, 1 - p_S, 1 - p_notS, base) if prev else pmi(Q_S, p_S, p_notS, base)
        else:
            info = preventive_power(p_S, p_notS) if prev else causal_power(p_S, p_notS)
        out.append(info - cost * (s.n_atoms - 1) - prevent_cost * prev)
    return out


def u_communicause_cmi(p, cost, case, q=None, prior="flat", base=2, prevent_cost=0.0, **kw):
    """CommuniCause with causal mutual information of the binary partition."""
    return _communicause("cmi", p, cost, case, q, prior, base, prevent_cost, **kw)


def u_communicause_pmi(p, cost, case, q=None, prior="flat", base=2, prevent_cost=0.0, **kw):
    """CommuniCause with pointwise causal mutual information pMI(X in S; Y=1 or Y=0)."""
    return _communicause("pmi", p, cost, case, q, prior, base, prevent_cost, **kw)


def u_communicause_power(p, cost, case, q=None, prevent_cost=0.0, **kw):
    """CommuniCause with Cheng's generative / preventive power (independent of the prior)."""
    return _communicause("power", p, cost, case, q, "flat", 2, prevent_cost, **kw)


ACCOUNTS = {
    "CogniCompress": u_cognicompress,
    "CC-cMI": u_communicause_cmi,
    "CC-pMI": u_communicause_pmi,
    "CC-power": u_communicause_power,
}


def predict_all(p, cost, case, q=None, **kw):
    """Dict account-name -> list of utilities (order of `statements(case, **kw)`)."""
    return {name: f(p, cost, case, q=q, **kw) for name, f in ACCOUNTS.items()}


def print_table(p, cost, case, q=None, **kw):
    res = predict_all(p, cost, case, q, **kw)
    names = list(res)
    print(f"case={case}  p={tuple(p)}  cost={cost}  {kw if kw else ''}")
    print(f"{'statement':<16}" + "".join(f"{n:>15}" for n in names))
    for j, lab in enumerate(statement_labels(case, **{k: v for k, v in kw.items() if k in ('disjunctions', 'prevent')})):
        print(f"{lab:<16}" + "".join(f"{res[n][j]:>15.3f}" for n in names))
    print()


if __name__ == "__main__":
    print_table((0.9, 0.1, 0.1, 0.1), 0.1, "1V")
    print_table((0.95, 0.6, 0.6, 0.05), 0.1, "2V")
