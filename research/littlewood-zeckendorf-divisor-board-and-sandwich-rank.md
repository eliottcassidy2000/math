# Zeckendorf addresses for powered divisor boards, and the 2–4–8 wheel rank

The [archived Ferrers stripes](https://github.com/eliottcassidy2000/math/blob/8038a74e4e85f31fdb57dfd71ae78df2f31290d7/05-knowledge/results/ferrers_zeckendorf_stripe_lanes_20261203/README.md) retain legal nonconsecutive Fibonacci addresses rather than identifying a color with a residue. The [2–4–6–8 sandwich chart](https://github.com/eliottcassidy2000/math/blob/8038a74e4e85f31fdb57dfd71ae78df2f31290d7/05-knowledge/results/twin_sandwich_2468_tetrahedral_gate_20261209.md) separately retains unit versus prime and blocked depth. Below, the divisor cut has a carry-free embedding and the sandwich has a marked rank and a different joint-pass test.

## The deleted-boundary Smith formula

For n≥2 and a,b≥1, use actual **nonzero residues**, not just proper gcd labels, on each axis of B(i,j)=[n divides i^a j^b]. Write e_p=v_p(n), M=max(a,b), and
```
D = product over p|n of (1+ceil(e_p/M)).
rank B = D − [a=1 or n squarefree] − [b=1 or n squarefree].
```
Every nonzero Smith factor is 1. To see this, first keep the zero residue on both axes. At a prime-power slot the cut at row valuation u is max(0,ceil((e_p−au)/b)). For a≤b all intermediate thresholds appear because the sequence falls by at most one; for a>b the positive cut values are distinct until hitting zero. Grouping both equal rows and equal columns therefore gives the zeta matrix of a chain of size 1+ceil(e_p/M), with one axis ordered in the reverse boundary convention. CRT then gives the zeta matrix of the product of these chains, hence D pivots.

The all-ones row is represented after deleting the zero residue iff some local valuation can decrease from e_p to e_p−1 while still satisfying a(e_p−1)≥e_p. This happens exactly when a≥2 and n is not squarefree. The same argument using b identifies the all-ones column. In the product zeta matrix, deleting the unique maximum row kills the maximum column; deleting the unique minimum column kills the minimum row. Once these forced zero rows/columns are discarded, the remaining matrix is the zeta matrix of the retained subposet, giving the formula and Smith factors. Checked against 3,075 literal matrices/rank replays: n=2,…,42, a,b=1,…,5 and fields of sizes 2,3,5.

## An optimal carry-free Zeckendorf marking

Reserve one block of ceil(e_p/M) positions for each prime in a fixed marked order, using only Fibonacci indices 2,4,6,…. Address a chain level h by turning on the first h slots of its block. There are no neighboring occupied Fibonacci indices, even across block boundaries. Inclusion of the resulting [Zeckendorf supports](https://web.williams.edu/Mathematics/sjmiller/public_html/math/papers/BenAri_Miller_Zeck_SIAM.pdf) is precisely the product order, so every board entry is a subset test and every row is the indicator of an order ideal. If L=Σ_p ceil(e_p/M), the highest Fibonacci index 2L is optimal for any inclusion embedding of the full board in legal Zeckendorf supports: a longest chain forces L strictly new bits in the top support, and those bits must be nonadjacent. Numeric order of the codes is not the divisor order; neither ordinary Fibonacci addition nor conjugating an arbitrary Young diagram gives this embedding.

For example p²qr with a,b≥2 gives three one-slot rails. The addresses are all sums of the Fibonacci weights 1,3,8, including 0: a literal eight-state cube with the inclusion matrix retained. In contrast, the p³ two- to three-step change shortens its only rail from two slots to one. Which zero-residue endpoints survive still has to be recorded separately.

## The sandwich is a diagonal read of the product board

For an odd wheel prime ℓ, translating a center c by t asks whether (t+c−1)(t+c+1) is nonzero mod ℓ. This is the complement of the zero-product board on the line j=i+2, not the product board's scalar total. Keep *all* centers and translations mod ℓ. After reflecting the translation labels t→−t, the matrix is C=J−S−S⁻¹, with S the cyclic shift, and its integer Smith form is 1,…,1,ℓ−2.

Proof: over characteristic other than 2, S+S⁻¹ is invertible (its determinant has absolute value 2 since S² is an odd cycle). The rank-one correction has a kernel only in characteristics dividing ℓ−2, when the kernel is exactly the constant line. In characteristic 2, summing Cx=0 forces sum(x)=0, since ℓ−2 is odd; then (S+S⁻¹)x=0 forces x constant, so x=0. The determinant lemma gives absolute determinant ℓ−2. As C is symmetric, in the exceptional characteristics its only row relation uses every row. Thus every proper subset of its named rows is primitive and independent over every field (and at ℓ=3 even the full matrix is unimodular).

For {2,4,8}, the mod-3 rows for 2 and 8 agree, while 4 lies on a different one-hot column. Adjoining any odd prime ℓ≥5 makes all three centers distinct there; the CRT tensor rows are then independent and primitive, since the local ℓ rows are part of an integral basis. **Rank rises from two to three, but a common passing translation is still impossible:** the mod-3 support of the middle row is disjoint from that of the outer rows. The outer pair alone translates by 100 to (101,103) and (107,109). This distinguishes independent reports from a common witness.

The same matrix applies at any odd prime power ℓ^k, with ℓ replaced by ℓ^k: the two factors differ by 2, so the full ℓ^k divisor must lie on just one flank. Replacing the mod-3 obstruction read by the weaker mod-9 obstruction read gives common passes at t≡1,3,5,7 mod 9 (the excluded shifts are 8,6,4,2,0). Those four classes are not prime-wheel passes, since none survives the common mod-3 test.

On the original three centers themselves, the unpowered proper divisor board distinguishes flank 9 from prime flanks (rank one versus zero), but flank 1 has no board and needs the unit tag; only the center 4 is an actual twin pair among the three. The new wheel calculation certifies finite incompatibility, not infinitude of twin pairs.
