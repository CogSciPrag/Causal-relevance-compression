# Proposed items: binary pMI vs. binary causal power

The description set is the one in the paper's "Experimental task" subsection: one-, two- and three-variable
descriptions for two-variable items, and one-, two- and three-value descriptions for one-variable items.
Every description also has a *prevent* variant. The one exception to this set is the last option of item 2V-B. Search code: `subsets.py`. Tables for the items below:
`python3 subsets.py proposed`. The older `proposed-items.md` covers only the cause-only set and is superseded.

## Criterion

- **Cost settings.** Linguistic cost c ∈ {.02, .05, .1, .2} per extra atom. An extra cost for using *prevent*,
  pc ∈ {0, .1, .2}, is a free parameter. Intervention priors are flat; log base is 2.
- **Robust order.** pMI or power robustly orders two options a, b if the utility difference has the same sign
  and is at least .1 for *all* 12 (c, pc) settings.
- **Discordant pair.** pMI and power robustly order the pair in opposite directions.
- **Selection.** An option set (3–5 sentences) qualifies if pMI and power each have a robust best option and
  those best options differ. Sets are ranked by their number D of discordant pairs.
- **Plausible options only.** Options are drawn from descriptions that pMI or power rates as positively
  informative, so no option is obviously false.
- **Mirror items.** Each item is paired with its mirror p → 1 − p, in which cause and prevent are swapped.
  pMI and power are both exactly symmetric under this map, so the mirror reverses which polarity each measure
  prefers. A set was kept only if the mirror also qualifies.

## Items

Verbs: "causes" = "causes them to develop blue wings"; "prevents" = "prevents them from developing blue wings".
Utilities below are at c = .1, pc = .1.

### 1V-A: p = (rice .4, wheat .1, oats .1, barley .05)

| option | pMI | power |
|---|---|---|
| rice causes | **.73** | .35 |
| barley prevents | .02 | **.65** |
| rice or wheat causes | .52 | .09 |
| rice or oats causes | .52 | .09 |

D = 3/6. The two disjunctions are tied by design: they are a matched filler pair.
Mirror (.6, .9, .9, .95): pMI → "rice prevents", power → "barley causes"; D = 3/6.

### 1V-B: p = (rice .3, wheat .2, oats .05, barley .05)

| option | pMI | power |
|---|---|---|
| rice or wheat causes | **.64** | .11 |
| oats or barley prevents | −.04 | **.60** |
| rice, wheat or oats causes | .45 | −.06 |
| wheat, oats or barley prevents | −.13 | .37 |

D = 3/6. The first two options split the cells the same way (S causes vs. the complement of S prevents).
Mirror (.7, .8, .95, .95): pMI → "rice or wheat prevents", power → "oats or barley causes"; D = 3/6.

### 2V-A: p = (warm&humid .6, warm&dry .3, cold&humid .2, cold&dry .05)

| option | pMI | power |
|---|---|---|
| warm or humid causes | **.72** | .23 |
| cold, dry prevents | .06 | **.66** |
| warm, humid causes | .52 | .41 |
| cold or dry prevents | .23 | .49 |

D = 5/6. The options are two De Morgan-dual pairs: (warm or humid causes ↔ cold, dry prevents) and
(warm, humid causes ↔ cold or dry prevents). In both pairs pMI prefers the *cause* framing and power the
*prevent* framing. The dual sentences have the same number of atoms, so c cancels within each pair.
Mirror (.4, .7, .8, .95): pMI → "warm or humid prevents", power → "cold, dry causes"; D = 5/6.

### 2V-B: p = (warm&humid .7, warm&dry .1, cold&humid .05, cold&dry .7) (diagonal pattern)

| option | pMI | power |
|---|---|---|
| warm or dry causes | **.76** | .37 |
| cold, humid prevents | .19 | **.70** |
| cold or humid causes | .63 | .33 |
| warm, humid causes | .41 | .48 |
| warm, humid or cold, dry causes | .55 | .38 |

D = 5/10. The last option names exactly the two high cells. It is a disjunction of two conjunctions with four
atoms, so it pays 3c. This type of description is not in the paper's set. For two-variable items, both diagonal
descriptions ("warm, humid or cold, dry" and "warm, dry or cold, humid", each with *cause* and *prevent*) are
added to the speakers' alternatives in the mock-up.

**This item no longer meets the selection criterion.** pMI is highest for "warm or dry causes" and power for
"cold, humid prevents" at all 12 cost settings, but at c = .02 the lead over the last option is below .1 (pMI at
every pc, power at pc = .2). The order of the last option relative to others depends on c (at pc = 0 or for two
*cause* sentences):

- "cold or humid causes" above it: pMI if c > .062, power if c < .125. The two measures are discordant only for
  .062 < c < .125, so this pair is not used as a qualitative contrast.
- "warm, humid causes" below it: pMI if c < .17, power if c < .048.

Mirror (.3, .9, .95, .3): pMI → "warm or dry prevents", power → "cold, humid causes"; D = 4/10. Here, too, the
pMI best is not robust at c = .02.

With the mirrors this makes 8 items, 4–5 options each.

## What the contrast amounts to

On the whole grid, the pMI/power split almost always follows one pattern:

- When base rates are low, **power** prefers the *prevent* description of the low cells. The preventive-power
  denominator P(Y=1 | not S) is then small.
- **pMI** prefers the *cause* description of the high cells, often as a disjunction.
- High base rates give the mirror image.

So the test of pMI vs. power is largely a test of how people choose between *cause* and *prevent* framings of
the same split of the cells, given the base rate. This is why the mirror items are essential. A general
preference for, or penalty on, *prevent* (pc) pushes the item and its mirror in opposite directions relative to
the two accounts, so it cannot imitate either one. It can be estimated as a separate parameter.

## Background accounts and caveats

- **K&L** rates all options of an item the same: they all use the full model. This holds in every set here.
  **CommuniCause with cMI** gives near-zero or negative values that ignore the cause/prevent framing. Neither is
  diagnostic here, and both can stay in the background.
- **Flat vs. lumped priors in pMI.** The two give different predictions on disjunctions. With lumped priors,
  pMI prefers the conjunction or the single best value (e.g. 2V-A: "warm, humid causes", .96). The flat-prior
  pMI predictions above therefore depend on the paper's flat-prior default. Equivalently, these items also
  separate flat-prior pMI from lumped-prior pMI.
- **Robustness threshold.** The threshold of .1 is in each measure's own units, bits for pMI and the 0–1 scale
  for power. How utility differences map onto Likert ratings is still open.
- **Counterbalancing.** Which probability goes with which food or tank condition should be counterbalanced.
