# The odd-prime Moore address needs at least 76 sites

Continue the [private-neighbor denominator test](https://github.com/eliottcassidy2000/math/blob/7ec4d4c175d0181100eef091aa60469fadb79fa9/research/lagrange-moore-halves-parity-four-site-eigenleg-obstruction.md) and compare the [weight-58 binary repair problem](https://github.com/eliottcassidy2000/math/blob/b57f09e2b377c59d160473b20e33d8d4333ab6dc/research/moore-half-address-positive-30-repair-obstruction.md). The two problems use the same pairing of marked sites, but odd character imposes an extra constraint on pairs. Throughout, condition on a degree-57 Moore graph.

**Theorem.** A nonzero vector in the kernel of (A+8I) over an odd prime field has support size at least 76. Size 76 is possible only in characteristic 3, in the sense that equality forces all the following data: two shores of 38, constant coefficients with opposite signs on them, an internal perfect matching on each shore, and exactly one exterior vertex on each cross pair having that pair alone in its support neighborhood. The remaining exterior vertices meeting the support label triples entirely within one shore. In each shore these triples decompose the complete graph minus its matching. No existence claim is made for this equality diagram. In particular the lower bound over ℱ₅ is 77.

## Neighbor slots and parity shores

Put (S=\operatorname{supp}x), (s=|S|). At any (v\in S), send each other mark (u) to its unique neighbor slot at (v): send an adjacent (u) to itself, and a nonadjacent (u) to their unique common neighbor. An inside slot (w\in S\cap N(v)) receives exactly (d_S(w)) marks (the mark (w) and all its support neighbors other than (v)). An exterior slot receives at least one mark because the equation at (w) must cancel (x_v\ne0). All 57 slots are nonempty. They have total excess (h=s-58) beyond one receipt each.

An exterior slot with exactly one receipt matches opposite coefficients, since its entire support neighborhood is a pair. Choose once and for all one representative from every residue pair {a,−a} and partition (S) into the two complementary sign shores. Those exterior single receipts are all across shores. For (v) in a shore whose opposite has size (k), let (d_0(v)) be its degree within its own shore. Its exterior single receipts and immediate opposite neighbors are distinct opposite marks, at most (k) total. Every other exterior slot uses at least one excess. Removing the exact excess spent on inside slots gives
```
d_0(v) >= 57 - h - k + sum_{w in S adjacent to v} (d_S(w)-1).
```

On the larger shore take a vertex of minimum same-shore degree δ. Its δ same-shore neighbors alone cost at least δ(δ−1). Consequently (57-h-k\le 2\delta-\delta^2\le1). Since (k\le\lfloor s/2\rfloor), this gives (s+\lfloor s/2\rfloor\ge114), or (s\ge76).

## Equality

At (s=76), both shores have size 38, (h=18), and the constant on the right of the degree inequality is 1 at every vertex. Sum over all vertices of (S). Then
```
s <= sum_v [d_0(v)-d_S(v)(d_S(v)-1)]
  <= sum_v [2d_S(v)-d_S(v)^2] <= s.
```
Thus every degree is one, all its edges are same-shore, and each per-vertex inequality is exact. The 38 opposite marks at each vertex all label exterior single receipts. Hence all coefficients on one shore are equal to one nonzero value and all on the other equal its negative. The 18 other slots are exterior and use exactly two receipts each, giving homogeneous triples. Their equation is ±3a=0, so the characteristic is 3. Any same-shore unmatched pair shares its unique common neighbor in one of these triples, proving the stated decomposition. There are 228 triples per shore.

For (B=A+8I) on the zero-sum address lattice, this improves the earlier private-neighbor bound: if (Bx\equiv0\bmod\ell) and the numerator is nonzero mod ℓ, it needs at least 76 nonzero coordinates mod 3 or 77 mod 5. This is an address-support lower bound, not a lower bound on the number of ties or a finite-field rank determination.
