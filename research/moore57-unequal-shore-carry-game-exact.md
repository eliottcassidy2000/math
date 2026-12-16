# The unequal-shore edge-query lie game saves exactly one question

Extend the [balanced carry theorem](https://github.com/eliottcassidy2000/math/blob/5ee4d81e2f172cf0b643bcf3fd85c0cd9334d133/research/moore57-punctured-carry-all-error-adaptive-strategy.md). The hidden state is a vertex of K(m,n) with any matching of query edges removed. A surviving edge asks whether the state is one of its two endpoints. Repeated questions are allowed, with at most e wrong answers. If m>n≥3 the exact worst-case cost is **m(e+1)−1**, resolving the one-question gap. The proof also works for m=n≥3 and then recovers m(e+1).

Give each candidate capacity one plus its remaining lie allowance (zero if eliminated). Let L and R be the two shore sums, and H the sum of the largest three capacities, padded with zeros. The upper potential is
```
B = max(L−1, R, H−1),
```
where the first shore is designated in advance. On reply no, subtract one from each live endpoint; on yes, subtract one from each live nonendpoint.

With one candidate there is nothing to do. With two, some edge tests exactly one (all vertices have degree at least two); repeating it resolves them in at most H−1 steps. With three or more, call a shore critical when its term in B attains the maximum. A critical shore has at least two live vertices: a sole candidate would leave at least two other positive capacities, forcing H−1 above the critical value. Both replies decrease a critical shore if queried through a live endpoint on it.

If H−1 is not critical, meet the critical shores arbitrarily; two sets of at least two live vertices cannot be completely separated by a missing matching. If H−1 is critical, choose an edge hitting every maximal triple. The complement of any edge already hits every triple. If the maximal triples share a vertex, take an edge through it, meeting the opposite critical shore if needed. Otherwise there are at least four vertices tied for the largest capacity a, so H=3a. At most three can belong to L (since L≤H) and at most two to R (since R≤H−1). If there are four tied vertices they span both shores, with at least two on L, and some edge joins tied vertices. Every maximal triple contains one endpoint when there are four. If there are five, necessarily three lie on L and two on R. Then L=H and both shores have at least two live top vertices; choosing any two top endpoints does not in general hit every maximal triple. However this five-way tie can actually occur, so the claimed potential needs an additional case.

For a five-way tie, L=3a and R≥2a, and taking an edge through two top vertices reduces L−1 but no-reply may leave a top triple entirely unaffected; thus this direct asymmetric potential is not a valid proof at such states. This note is not a theorem until that case is handled.
