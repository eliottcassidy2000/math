# Exact tournament edit cost of the trace-line Frobenius clock

This extends [Ramanujan's nine-mark calculation](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_affine_sidon_multiplier_tournament_flip_obstruction_20261212.md). On the q=p^e Bose–Chowla trace line (p odd), let σ be Frobenius x→x^p acting on its q marks. Compare the orientation of a tournament with the orientation transported by σ, allowing a cut switch and optionally global converse. Minimize the number of unordered pairs whose orientations disagree over all starting tournaments and available cuts.

**Result.** With cuts but without converse, the minimum is the number C of nontrivial Frobenius vertex cycles. With global converse also allowed, it is zero if e is odd and C if e is even. Thus e=1,3,5,… permits an exactly transported reversed tournament without any cut; e=2,4,… forces one physical error per nontrivial Frobenius cycle even after both operations.

## Edge orbit calculation

For a cut let α_U be the product of its ±1 switch labels at the vertices of cycle U. Along one orbit of unordered edges, success on every edge is possible exactly when multiplying all equations around it gives +1. If the product is −1, one mismatch is necessary and sufficient, independently of the other edge orbits (orient around the orbit, choosing where the single failure occurs). Global converse contributes a factor (−1)^(orbit size).

Every even cycle of length ℓ has one antipodal edge orbit of size ℓ/2. Traversing that orbit exchanges endpoints, contributing −1, and every vertex is used once, contributing α_U. Thus the no-converse orbit is frustrated when α_U=+1. With converse it is frustrated when −α_U(−1)^(ℓ/2)=−1. The remaining edge orbits within that cycle have size ℓ and a trivial cut product, so give no frustration. Between two vertex cycles, endpoints cannot exchange. In particular the orbit from any even cycle U to the unique fixed vertex has length ℓ even and cut product α_U (the fixed vertex occurs ℓ times), so it is frustrated when α_U=−1 regardless of converse. Consequently any antipodal orbit requiring α_U=−1 trades its mismatch for at least one mismatch at the fixed vertex. Using the empty cut attains the respective lower bounds: one per even cycle without converse, or one per cycle divisible by four with converse. All other edge orbits still work: distinct vertex cycles here consist of even cycles and one fixed vertex, so their cross orbit lengths are even.

## Match those orbits to the field periods

Write e=2^t u with u odd. The trace-line fixed count of σ^g for g|2e is 1 when g|e and p^(g/2) otherwise. Hence there is exactly one fixed vertex and every other period is 2^(t+1)v for v|u. When t=0 these lengths are 2 mod 4; when t≥1 all are divisible by four. The exact number C is obtained by summing
```
(1 / (2^(t+1) v)) Σ_(w|v) μ(v/w)(p^(2^t w)−1)
```
over v|u. In particular e a power of two gives C=(q−1)/(2e). For q=9 the answer is two even with converse; for q=27 there are five nontrivial cycles, but global converse makes every orbit simultaneously feasible.

Without cut switches, for either fixed choice of converse the number of orientations attaining the minimum is 2^E times the product of edge orbit lengths over its frustrated orbits, where E is the number of unordered-edge orbits. Each ordinary orbit admits two consistent orientations, and each frustrated orbit admits two choices for each possible position of its sole mismatch. This recovers 4,096 for q=9 without enumerating tournaments. The calculation tracks labeled orientations, not conjugacy classes or possible Hamiltonian counts.
