# Exact-row adaptive Gilbreath budgets: nine and fourteen

In the trusted-span full-wheel model of [Shannon's three- and four-error fixed bank](https://github.com/eliottcassidy2000/math/blob/20c94a084f03ec17bd4e4f5167c4c306821fddfa/research/shannon-gilbreath-frontier-three-four-errors-and-ceiling.md), condition on the entire supplied third row being exactly the reference W. The sharp adaptive number of extra physical reads is **nine with three wrong reports and fourteen with four**. These are lower bounds for the overall adaptive problem, for which nonexact starting rows might be harder. With two errors and no span read, the same generalized lower certificate directly gives six, matching [Hadamard's adaptive bound](https://github.com/eliottcassidy2000/math/blob/0069f28753fce442e21180c07f1b9e64b067e7f0/research/hadamard-gilbreath-spanfree-two-errors-eleven-fixed-six-adaptive.md).

## General lower certificate, even for overlapping supports

Fix one target with e remaining errors. Each rival j has budget b_j and a physical mismatch support relative to this target. Let ν be the least size of a set that hits support j at least b_j+1 times. On the path that always reports the target, a correct policy needs at least ν reads. At the **last query needed to eliminate the last surviving rival**, answer like that rival instead, then keep doing so. The rival has not exceeded its error allowance (it had exactly zero allowance before this query), and the target needs e+1 discrepancies in total before elimination. Thus the worst depth is at least ν+e, without requiring disjointness. This generalizes the [three-arm zero-budget star](https://github.com/eliottcassidy2000/math/blob/f4d111f1ae86c6cc360cede7e81464e2d1302809/research/gilbreath-exact-row-adaptive-star-lower-bound.md).

For exact W and trusted span, the A, B and C single-edit families have distance two and disjoint supports, giving ν≥3(e−1). At e=4 the edit at raw prefix index 26 (166→162), in the {23,24,25,26} erased-cell branch, has distance four and disjoint support from all three. It adds one, giving ν≥10 and a lower bound of fourteen. At e=3 the lower bound from the first three arms is nine. With no span and e=2, use A, B and the shortened-endpoint rival of third-row distance one instead; their disjoint support demands 1+1+2, hence six after the target allowance is added.

## Trusted-span upper: screen each family until its rivals are gone

Use the [published radius-four census](https://github.com/eliottcassidy2000/math/blob/cab0e39eda1ad7574945208e1379efa76aeb845c/research/shannon-gilbreath-frontier-two-wrong-reads-ten-checks.md). Only true rows within distance e of exact W can be present now. Both reference tapes agree on every query below. Use these ordered queues of physical addresses (zero-based):
```
 A: gaps 11,12; row 1 cells 10,12; row 2 cells 9,10,11
 B: gaps 15,16,17,18; row 1 cells 14,16,18
 C: gaps 44,45; row 1 cells 43,44; row 2 cell 43; prefix slot 44;
      then row 2 cell 42 if still needed
 D: gaps 25,26; row 1 cells 25,26; row 2 cell 24
```
A and B take their own simple edits and also take the combined A+B, A+C and B+C edits (assign each to any A/B it contains). D takes the central 166→162 pair of rivals at distance four; skip it for e=3. C takes the terminal edit 282→288 and the three other terminal-only shapes, two at distance three and one at distance four. A target phase difference at the earlier 78/82 site does not alter these assignments.

For exact verification from the radius-four list, use anchored prefix slots **including** the fixed initial zero just for the next sentence: the additional terminal shapes change slots {44,45}, {43,44,45}, and {40,41,42,43,44,45}; C's first six queries differ on all terminal shapes, while its seventh differs on the nearest one. The other queues differ from both targets at every displayed read for each assigned tape. In C, if the targets are still possible after six queries, at least two of those responses matched the reference, so all terminal rivals at distance three or four are already killed when e=4 (and also when e=3). Only the nearest shape can need the seventh, and the seventh hits both of its phase versions.

Process the queues in any family order, cutting each queue short as soon as its assigned rivals are gone; reject when both targets are impossible. Each live family is killed after at most b_max+1 reference answers in that queue. In C the last usable address is only needed under the distinct support condition just verified. While a target is possible, all extra nonreference answers together number at most e. If the last query instead rejects the target on the (e+1)-st nonreference answer, its queue had not yet received b_max+1 reference answers, so saves one. Thus the depth is at most the sum of baseline requirements plus e: 2+2+2+3=9 or 3+3+3+1+4=14. The five-error physical impossibility is unchanged; no prime-adjacency claim is made.

This is a finite named-register example of the [observation atlas's separate residual budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the lower comparison spends each rival's own budget on the same transcript, then retains the target budget as a second cost. By contrast a fixed-bank Hamming-distance test values all mismatches simultaneously.
