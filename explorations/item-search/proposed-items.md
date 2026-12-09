# Proposed diagnostic items

Generated with `search.py` (grid of p in {.05, .1, .2, ..., .9, .95}, cost c in {.02, .05, .1, .2},
flat intervention priors, log base 2). "Prediction" = the set of descriptions with maximal utility;
an item is *robust* if that set does not change for any c in the grid. Full utility tables:
`python3 -c "from predictors import print_table; print_table((.9,.8,.7,.1), .1, '1V')"`.

Cell order: 1V `x1..x4` (rice, wheat, oats, barley); 2V `x11&x21` (warm & humid), `x11&x22`
(warm & dry), `x12&x21` (cold & humid), `x12&x22` (cold & dry). The value-to-label mapping should
be counterbalanced in the experiment.

## One-variable items

| item | p = (p1, p2, p3, p4) | CogniCompress | CC-cMI | CC-pMI | CC-power |
|---|---|---|---|---|---|
| 1V-A "one high" | (.9, .1, .1, .1) | all 14 tied | x1 | x1 | x1 |
| 1V-B "two high" | (.9, .8, .05, .05) | all 14 tied | x1∨x2 = x3∨x4 | x1∨x2 | x1 |
| 1V-C "three high" | (.9, .8, .7, .1) | all 14 tied | **x4** | x1∨x2∨x3 | x1 |

- 1V-A is a baseline: the three binary-partition (CommuniCause) predictors agree, and only Kinney & Lombrozo (K&L) predict indifference.
- 1V-B and 1V-C give four different predictions. CC-cMI cannot tell a set from its complement. In 1V-C it rates "barley causes blue wings" highest, because barley is the one *low* outlier. pMI prefers the disjunction that covers the high values. Causal power prefers the single best value.
- 1V-B is robust only with p3 = p4 = .05. With (.9, .8, .1, .1) it already changes at c = .2.

## Two-variable items

| item | p = (p1, p2, p3, p4) | CogniCompress | CC-cMI | CC-pMI | CC-power |
|---|---|---|---|---|---|
| 2V-D "main effect" | (.9, .9, .1, .1) | warm = cold | warm = cold | warm | warm |
| 2V-E "three high" | (.9, .9, .9, .1) | 4 conjunctions tied | **cold & dry** | warm = humid | warm = humid |
| 2V-F "additive" | (.95, .6, .6, .05) | 4 conjunctions tied | **cold & dry** | warm = humid | warm & humid |
| 2V-G "XOR" | (.9, .1, .1, .9) | 4 conjunctions tied | 4 conjunctions tied | warm&humid = cold&dry | warm&humid = cold&dry |

- 2V-D: K&L and CC-cMI ignore direction. They rate "cold causes blue wings" as good as "warm causes …". pMI and power do not.
- 2V-E and 2V-F: CC-cMI again picks the cell with the deviant *low* value. In 2V-F (an additive two-factor pattern) pMI and power split: pMI prefers a single variable ("warm"), power prefers the conjunction ("warm & humid"). This is the only robust 2V pattern on the grid in which all four accounts differ, up to relabelling. The other such items are noisier variants like (.95, .7, .05, .9).
- 2V-G: only splits the directional measures (pMI, power) from the direction-blind ones (K&L, cMI).

## Caveats

- K&L's 2V predictions depend on the cost. At c ≥ ~.4 it switches from the full model to a pruned model. CC-cMI switches the same way, since the two have identical costs in 2V. The grid above stays below that switch, so a high fitted cost would change the K&L column for 2V-E/F/G.
- These are argmax-level predictions only. Several runner-up gaps are small, e.g. 1V-B under pMI: .82 vs .68. For the analysis it is better to compare full rating profiles, for example rank correlations between each account's utility vector and the mean ratings.
