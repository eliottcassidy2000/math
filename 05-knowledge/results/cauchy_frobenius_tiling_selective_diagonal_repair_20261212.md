# Sharp diagonal repair for the small Frobenius strata of a tiling chart

**Marked finite support model.** [Euclid's equivariant chart cover](https://github.com/eliottcassidy2000/abstract-structures/blob/09cb69ce48f1905f8c1deacf32cf9e0c428d5a2f/mechanisms/euclid-frobenius-equivariant-tiling-chart-cover.md) cannot cover a populated Frobenius period stratum of size one or two with all diagonal slots omitted. Here is the exact repair if changing the number of ports is not allowed.

Use three copies of the same port set, with the same marked permutation $F$. In a chart, independently identify each physical bank with an abstract copy by a permutation commuting with $F$. Ordinarily keep coordinate triples with three distinct abstract labels. Repair by selecting some previously absent diagonal **pair slots**, tagged by the leg (12, 23, or 13) and the abstract label of the equality. A triple is kept precisely when every equality in it is among those restored slots. Require the set of restored slots on each leg to be $F$-invariant. The budget $b$ counts geometric pair slots per chart, not just $F$-orbits. Thus on a two-cycle one whole restored diagonal orbit costs two. The following minima allow the same abstract repair pattern to be reused in every chart. The lower bounds even apply if patterns are allowed to differ by chart within the stated budget.

| Isolated stratum | Per-chart budget $b$ | Minimum charts |
|---|---:|---:|
| One fixed port | fewer than 3 | impossible |
| One fixed port | 3 | 1 |
| Two fixed ports | 0 | impossible |
| Two fixed ports | 1 | 8 |
| Two fixed ports | 2 | 4 |
| Two fixed ports | 3, 4, or 5 | 2 |
| Two fixed ports | 6 | 1 |
| One two-cycle | 0 or 1 | impossible |
| One two-cycle | 2 or 3 | 4 |
| One two-cycle | 4 or 5 | 2 |
| One two-cycle | 6 | 1 |

For example, two fixed ports can be repaired with just **one** tagged diagonal slot per chart, but then need eight charts; if the two ports are exchanged by Frobenius, restoring a singleton is forbidden and the first possible repair costs **two** slots and needs four charts.

## Proof and reconstruction

On two labels the triple space is the binary cube. Every chart is a translation on that cube, because each of the three bank permutations can independently swap the two labels and still commutes with either possible $F$. There are six nonconstant triples: exactly one pair is equal. Each of the six missing diagonal pair slots, once restored, admits exactly one such triple. The remaining two triples are constant; one is admitted precisely when all three pair slots at its repeated label are restored.

For two fixed ports and $b=1,2$, a chart therefore admits at most $b$ triples. For $b=1$, translate its singleton through the eight vertices. For $b=2$, restore both slots on a single leg. The admitted triples are two opposite vertices of the cube, and four translates partition the cube. For $b=3$, restore all three legs at the same label. The chart admits all four triples whose majority is that label, and simultaneous exchange on all three legs gives the other four. Additional slots are unnecessary through $b=5$, and no chart with an omitted equality can cover the whole cube. At $b=6$ everything is restored.

For one two-cycle, the two slots on each leg form a Frobenius orbit and must be restored together. One full leg gives the opposite-vertex pair just used, requiring four translates. Two full legs leave just one pair inequality; its four satisfying triples and their translate under a swap in one endpoint cover the cube. Three full legs leave nothing to check. The one-port case is immediate because its only triple has three equalities. The local optimal constructions can use disjoint charts on their own cube; no cancellation is needed there. Exhaustive check enumerated all 64 repair patterns for the fixed ports, the eight invariant patterns for the two-cycle, and all cube translations independently, computing the exact set cover number for each pattern.

## Joining different periods

Bank permutations commuting with $F$ preserve exact period. A triple in three different strata has no possible equality; a triple in exactly two has at most one possible equality, on its repeated-period pair. A full cover of the repeated stratum already guarantees a chart allowing that pair (complete it arbitrarily to a triple within the stratum). Thus choose local banks independently and synchronize them slotwise, repeating charts if necessary. This gives the global optimum number of charts as the **maximum** of the local optima for any prescribed per-stratum repair budgets; necessity follows by restricting to triples wholly within a stratum. Leave strata of size at least three unmodified and use their existing diagonal-free banks.

In particular the minimum total repair budget for any finite marked port permutation is
$$
3\,\mathbf1_{\{\text{exactly one fixed port}\}}
+\mathbf1_{\{\text{exactly two fixed ports}\}}
+2\,\mathbf1_{\{\text{exactly one two-cycle}\}},
$$
where the last condition refers to the exact-period-two stratum (so it is independent of any fixed ports). These local repairs belong to disjoint sets of slots, and hence are simultaneously attainable. Across multiple strata, a cover is not necessarily a partition; integral inclusion–exclusion on legwise intersections reconstructs the contraction in every characteristic as in [the original chart argument](https://github.com/eliottcassidy2000/abstract-structures/blob/3eb1fd1aa6c028347d36a9cf977c0efe34c4438c/mechanisms/euclid-marked-tilings-three-chart-matrix-multiplication.md).

## Why the test matters

The repair is in actual diagonal matrix entries (including the output pair), not a count of unlabeled tilings. In a Frobenius-semilinear comparison those entries need not be literal zeros or ones after transporting the frame: the calculation identifies what a registered finite support presentation must carry, not where a cross-place lattice or absolute Frobenius comes from. In the [OpenAI labeled-wire setup](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/build/intro.tex), relabeling is local when all indices of a leg stay at its site. The repair here changes the leg support itself. It is not legitimate to charge only a numerical agreement of unregistered output summaries.

Three archive transfers: [paid root exceptions](https://github.com/eliottcassidy2000/math/blob/1520a49dc53d71e589e2d5b755f934e42e5e716a/05-knowledge/results/paid_root_cycle_budget_20261026/README.md) distinguish an explicit extra port from merely raising a rank bound; [heavy phase cells and owner-switch skeletons](https://github.com/eliottcassidy2000/math/blob/1520a49dc53d71e589e2d5b755f934e42e5e716a/07-reflections/lrc14-the-missing-state-is-heavy-phase-cells-and-owner-switch-skeletons-codex-S10.md) require marking which local phase can be repaired; the [even-seam trade classification](https://github.com/eliottcassidy2000/math/blob/1520a49dc53d71e589e2d5b755f934e42e5e716a/05-knowledge/results/ramanujan_even_seam_minimal_trade_classification_and_span_20261211.md) uses switches of entire port blocks, analogous here to restoring an entire two-cycle orbit rather than a single member. None of the older output counts proves this support cover by itself.
