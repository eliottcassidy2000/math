# Gathering odd layers gives the sharp marked disagreement envelope

For fixed excess E≥1 in the [regular-clock winding model](https://github.com/eliottcassidy2000/math/blob/377b9cffa4903e67bd672c128e029405e41f8264/05-knowledge/results/hadamard_regular_tournament_certificate_exact_circular_stability_20261211.md), set k=floor(sqrt(E)), j=E−k², L=2k+1, and c_E=k+j/L. For every sufficiently large odd marked order n the maximum disagreement count M_E(n) satisfies
```
c_E n − 2L c_E < M_E(n) ≤ c_E n.
```
Equality with c_E n holds whenever n is an odd multiple of L with n≥3L. In particular the exact fixed-E leading coefficient is the piecewise-linear interpolation of sqrt(E) between consecutive squares, strictly smaller than sqrt(E) at nonsquares. More uniformly the bounds apply for n≥3L; the error is O(E) over those parameters.

**Upper bound.** Each disagreement in the odd-cost coordinates is a forward odd-length interval with full cut occupancy E. Each odd length can occur at most n times. Put m for the disagreement count. Counting every arc at charge L, and granting the largest possible discounts for the shorter lengths, yields
```
nE ≥ Lm − n Σ_(i=1)^k [L−(2i−1)] = Lm − n k(k+1).
```
This simplifies to m≤c_E n.

**Realization on the divisible orders.** Include every interval of each of the lengths 1,3,…,2k−1, giving exactly k² units across each cut and kn arcs. Of length L, include the intervals whose starts belong to any j fixed residue classes mod L. Every cut is crossed by exactly j of those intervals, since in its preceding L possible starts each residue occurs once. This gives c_E n arcs and occupancy E precisely.

**Splice any other odd order without paying extra defect.** Let n′≤n be the largest odd multiple of L, so n−n′ is even and <2L. Start from the equality construction on n′ and insert n−n′ new labels at one cut, keeping all old endpoints. Every one of the E intervals crossing that cut is lengthened by n−n′; all others are unchanged. Hence every cut, including new ones, still has occupancy E. Length parity remains odd, and the maximum length is at most L+n−n′≤n−2 since n′≥3L. No endpoints coincide or repeated pairs arise. In odd-cost coordinates each retained interval corresponds to a legal reference-clock disagreement arrow; constant cut occupancy means zero divergence, so reversal preserves regularity. The arc count stays c_E n′, proving the lower bound.

For E=2 the work on [that shell's exact finite diameter](https://github.com/eliottcassidy2000/math/commit/2553c808b43ce331135833cb046e275be1a76b90) further resolves the bounded integer remainder and counts the farthest states. The splice proves the general leading coefficient without enumerating the finite state transfer.
