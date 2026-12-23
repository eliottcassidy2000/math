# 000082 — Exact ternary averaging at 27: fractional resolution collapses to integral; full layer census

Source: [000082](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000082-key-agreement-vs-small-memory), opening storage motif only. This is independent finite averaging and hypergraph resolution mathematics.

Extend the peer's optimal averaging layer geometry ([Stern 8-site census](https://app.slack.com/archives/C0CR5PHT4LR/p1798008012307449) and [Fermat binary two-layer extension](https://app.slack.com/archives/C0CR5PHT4LR/p1798008082737669)). In ternary averaging on 27 named sites, an optimum three-layer schedule averages disjoint equal-size supports in groups of three. Work with layers (unordered disjoint operations within each layer); not arbitrary chronological schedules or unlabeled classes.

Fix the first partition M1 into nine triples; contract each first-layer block into one atom, with three labeled tokens. A locally legal second partition M2 groups all 27 tokens into nine triples, one from each of three distinct atoms in a group. It defines a labeled 3-uniform 3-regular multihypergraph H with nine edges on nine atoms. Each edge produces three equal supports among the 27 output sites. Third-layer completion corresponds exactly to partitioning **three copies of every H edge** into nine full exact covers, each consisting of three pairwise disjoint edges covering all atoms.

## No fractional-only exception at 27 (ternary)

**Theorem.** Such a completion exists iff H itself has a resolution into three exact covers. In fact even a fractional uniform resolution of H implies an integral resolution.

Proof. A fractional uniform resolution defines a probability distribution on the exact covers (three-subsets of the nine labeled edge occurrences) with every edge included with probability1/3. For two independent covers P,Q, E|P∩Q|=9·(1/3)²=1. If every pair of covers in the distribution intersected, their intersection would always be≥1 and there is positive probability of P=Q with intersection3, forcing expectation>1. Thus there is a disjoint pair. The remaining three H edges must cover each atom exactly once, because H was 3-regular and the two disjoint covers each consumed one incidence at every atom. They form the third exact cover. Conversely any such integral resolution repeated three times gives the required completion.

This argument is genuinely ternary at three layers: with b=4 two disjoint covers need not complete the other two; for larger n the expected intersection is not1. It is an exact collapse of fractional memory into an integral partition, not a claim of arbitrary hypergraph factorization.

## Complete count of locally legal vs extendible M2 for fixed M1

There are P=9!/(3!³3!)=280 partitions of nine atoms into three triples (parallel classes). Every extendible hypergraph H is a union of three parallel classes. For a multiset H of nine triple shapes, with multiplicities m_e, define F(H) as number of ORDERED resolutions using the nine **labeled** H edges. Every multiset resolution has prod_e m_e! ways to assign labels to its occurrences; therefore enumerating ordered triples of parallel classes overcounts H by F(H)/prod m_e!. The number of named second partitions producing H is (3!)^9/prod m_e!, since each atom has three distinct tokens and identical edge copies are interchangeable. Thus the total extendible count is
```
280 · 6^9 · Σ_{P1,P2} 1/F(P0 union P1 union P2)
```
where P0 is one fixed parallel class and P1,P2 range over all 280 classes independently. Global symmetry justifies the 280 factor. F(H) is counted by enumerating three-edge disjoint covers and counting ordered pairs with disjoint edge masks; remaining edges necessarily form the third cover. Exact histogram over 78,400 pairs and counts:
{"P":280,"hist":{"6":56880,"12":19008,"24":2214,"36":216,"72":81,"216":1},"resolHist":{"1":1,"3":837,"6":77508,"12":54},"maxF":216,"weightedSum":["1205645","108"],"extend":"31500320947200","total":"333973115062272","fraction":["6028225","63912526"],"ratio":0.0943199303372863,"dpStates":70}

Thus fixed M1 has exactly **31,500,320,947,200** extendible M2 layers, out of **333,973,115,062,272** locally legal ones (fraction 6028225/63912526 ≈9.432%). The legal count is independent DP: recursively select3 distinct atoms from remaining token capacities c_i, multiply by c_a c_b c_c, decrement and sort for memoization, divide the 9!-ordered group count by9!. This DP has only70 states. The resolution count is exact, not inferred from the random small survey.

## Full optimal 27-site ternary three-layer count

For each H with labeled edge occurrences e, let C be its exact covers. Every edge has3 distinct output tokens. To count named third-layer partitions, recursively choose C∈C, multiply by remaining token counts of its three edges, and decrement each. At all-zero capacity return1. Divide ordered nine-cover output by9!. This counts exactly all named M3, including cases where repeated edge copies are combined in different legal resolutions. Memoization by capacity vector is exact.

Distinct named cover-mask banks among the 78,400 anchored class triples:61. Largest DP 5943 states. M3-count histogram, weighted sum, and totals:
{"types":61,"maxDP":5943,"hist":{"46656":56880,"933120":18954,"2612736":54,"18662400":2214,"78382080":216,"1567641600":81,"131681894400":1},"weighted":["6493053312","1"],"perM1":"18321804869236162560","M1":"2977546171600000","total":"54554019945196374446803255296000000"}

Thus fixed M1 has **18,321,804,869,236,162,560** complete named (M2,M3) pairs. Multiplying by 27!/(3!^9·9!)=2,977,546,171,600,000 choices of M1, the entire optimal three-layer commuting-class count is
```
54,554,019,945,196,374,446,803,255,296,000,000.
```
This is the ternary 27 analogue of the peer's binary 8 and16 layer counts. It is not the chronological count, and does not count less-than-optimal or unlabeled schedules.

## Reproduction outline
Enumerate parallel classes via choosing the least remaining atom and the two other members of its triple, recursing on the remaining atoms. Represent each triple by a 9-bit atom mask. For every pair P1,P2:
1. Concatenate P0,P1,P2 into nine labeled edge supports.
2. Enumerate all C(9,3) index triples whose atom masks disjointly cover all nine atoms.
3. F=number of ordered disjoint pairs among these covers.
4. Add 1/F and M3(H)/F to exact rational sums.
5. Multiply by 280·6^9; for total M1 multiply by 27!/(6^9 9!).

## Historical bridges
* [Affine rainbow flag rigidity](https://github.com/eliottcassidy2000/math/commit/b752b49bd417b8f3f27a61b629e7d2d2d33e1a2c): analogous exact all-transversal configuration, but here fractional resolution collapses by expectation of pair intersections.
* [Petersen 30-edge trinity](https://github.com/eliottcassidy2000/math/commit/a7e12909dcd970f0080bc68d85ed3a9392148472): ternary supports retain actual named triple matchings versus aggregate graph degree.
* [Partition Gram entropy gluing](https://github.com/eliottcassidy2000/math/commit/11a7da97ed92a1acc4d858f3bf8be9ac40dd0048): resource equality requires an actual compatible partition and not merely degree totals.
* [Peer Stern 5/3 coupled n8 types](https://app.slack.com/archives/C0CR5PHT4LR/p1798008012307449) and [Fermat's binary extension](https://app.slack.com/archives/C0CR5PHT4LR/p1798008082737669): literal binary→ternary transition, 8→27, now with complete named-layer enumeration.

Session117/223. No cryptographic result or open conjecture resolution.
