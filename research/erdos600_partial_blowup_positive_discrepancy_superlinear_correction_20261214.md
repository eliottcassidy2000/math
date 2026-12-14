# Positive discrepancy gives a superlinear partial-blowup gain in Erdős #600

Write F_b(m) for the maximum edge count when every edge belongs to at least one and at most b triangles. The [positive four-vertex rounding construction](https://github.com/eliottcassidy2000/math/blob/82fc58a7b169cbe16f10520ac62df39b007764be/research/erdos600_partial_blowup_positive_four_vertex_rounding_20261214.md) gives a correction of order F_1(m)/m at any fixed interior dilation m→n≤2m. Positive discrepancy strengthens this to **m^(4/3−o(1))**, for every sufficiently large parent m:
```
F_2(n) ≥ (n/m)² F_1(m) + m^(4/3−o(1))
```
uniformly when 1+η≤n/m≤2−η for fixed 0<η<1/2. This does not prove an eventual pointwise gap: F_1(n)/n² may exceed the parental normalized density. It says such an uphill step must pay a larger, quantitative price at every small-gap order.

## 1. Transfer any induced-subgraph discrepancy without regularity

Let G be a graph obeying cap b, of order m, edge count e and average degree d; write p=e/binom(m,2). For n between m and 2m put t=n/m, δ=min(t−1,2−t). Vertex-copy weights x_i∈[1,2] conserving sum n retain every marked witness: an edge between blown-up fibers over uv has a number of triangles equal to the sum of the copy weights of original common neighbors, hence between 1 and 2b after rounding.

For a subset S of size sm, define y_i=1_S(i)−s and Δ_S=∑_(i∈S) d_i−2es. The feasible copy vector is x=t·1+εδy with ε∈{±1}. With Q(x)=∑_(ij∈E) x_i x_j, exact expansion gives
```
Q(x)−t²e = εtδ Δ_S + δ²[e(S)−s²e−s Δ_S].
```
Choose ε to match the sign of Δ_S. Since t≥δ, the retained linear degree term pays the entire cross-term from centering. Thus the gain is at least δ²(e(S)−s²e), with no regularity or approximate-regularity hypothesis. Finally
```
e(S)−s²e = [e(S)−p binom(|S|,2)] − e·s(1−s)/(m−1).
```
Taking S for the maximum positive discrepancy yields the exact universal correction
```
F_(2b)(n) ≥ t² e + δ² (disc⁺(G) − e/[4(m−1)]) − (b+2)/8.
```
At b=1 replace the final error by 1/3. This is the same nonedge-pivot rounding of the four-vertex construction: opposite shifts on nonedges are affine in the score and reduce the number of fractional coordinates until those vertices form a clique of size ≤b+2. Then round within the clique preserving sum and marginals. The loss is one half of the sum of marginal variances, at most (b+2)/8, and at most 1/3 on a triangle with an integral total. Only the method of obtaining a high fractional score changed.

## 2. The superlinear correction and its meaning

For a cap-one extremizer, the Ruzsa–Szemerédi/Behrend lower bound gives d=m^(1−o(1)), while triangle removal gives d=o(m). Apply [Janzer–Tomon–Yip, Theorem 1.2](https://arxiv.org/html/2609.37961v2): graphs of average degree d≤(1/2−ε)m, **not necessarily regular**, have disc⁺(G)=Ω_ε(m d^(1/3)). This strengthens the earlier bound of [Räty–Sudakov–Tomon](https://people.math.ethz.ch/~sudakovb/positive-discrepancy-and-eigenvalues.pdf). Both the normalization correction O(d) and the rounding loss are lower order. Fixed interior dilations therefore give the stated m^(4/3−o(1)) gain.

In particular, if the cap-one-to-cap-two gap at order n is bounded, then for **every** fixed-interior parent m with m∼n one needs
```
F_1(n)/n² − F_1(m)/m² ≥ n^(−2/3−o(1)).
```
More generally the inequality gives a superlinear gap whenever at least one such parent has equal or larger normalized density. The near-quadratic gap windows proved by subscale cloning are separate: this result strengthens the *local interpolation* correction and does not assert those windows cover every order.

If the parent happens to be d-regular, [Janzer–Tomon–Yip's minimum-bisection theorem](https://arxiv.org/abs/2609.37961) instead yields a correction Ω(δ² m d^(1/3))−O(1) when d≤(1/2−ε)m. Indeed a balanced ±1 sign from their cut has adjacency quadratic value Ω(m d^(1/3)); center its sum and rescale by 1+O(1/m) if m is odd. In a regular graph the linear degree term then vanishes, so the sign score transfers directly. No regular extremizer assumption is used in the unconditional bound above.

**Atlas dictionary.** The [change-of-size card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) requires the actual vertex fibers to be preserved. Here 1≤x_i≤2 retains every named witness. The new sign is not itself a vertex partition of the desired size; centering and compensating its degree term are what make the discrepancy score a legal copy fluctuation.
