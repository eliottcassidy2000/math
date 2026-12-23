# THM-288: Maximum-Degree Multilinear Coefficients and the Reversal Cancellation

**Status:** PROVED with corrected Statement A and proof (2026-12-23).
**Filed by:** opus-2026-04-04-S2
**Depends on:** THM-287, OCF

## Statement A (Max-degree coefficients at odd n)

For odd n at least five the maximum degree is n−1. A coefficient at
this degree is nonzero exactly on a spanning path of chord tiles. Its
value is ±2. An all-tile Hamiltonian cycle can contribute one degree below
its canceled leading term. The previous restriction to cycles having one
base-path arc is **RETRACTED**. At three vertices there is only one tile.

## Statement B (Reversal Cancellation Theorem)

For any odd integer L and any L-element tile subset S: the sum

  Σ_{C: directed L-cycle using exactly tiles S, no base-path arcs} (-1)^{f(C)} = 0

where f(C) = number of forward-direction tile arcs in C.

In particular: degree-L contributions from all-tile-arc L-cycles vanish when L is odd.

## Proof of Statement B

**The Reversal Involution:** For any directed cycle C = (v₀, v₁, ..., v_{L-1}),
define C^rev = (v₀, v_{L-1}, v_{L-2}, ..., v₁). This reverses the traversal order.

If C uses tile (x,y) in the forward direction (x-1 → y-1), then C^rev uses it
in the backward direction (y-1 → x-1). So:

  f(C^rev) = b(C) = L - f(C)

Since L is odd:

  (-1)^{f(C^rev)} = (-1)^{L-f(C)} = (-1)^L · (-1)^{-f(C)} = (-1) · (-1)^f = -(-1)^{f(C)}

Therefore each pair (C, C^rev) contributes:

  (-1)^{f(C)} + (-1)^{f(C^rev)} = (-1)^{f(C)} - (-1)^{f(C)} = 0

The involution is **fixed-point-free**: C = C^rev would require v_i = v_{L-i} for all i,
but v₀ = v₀ (trivially) and v₁ = v_{L-1}, ..., which for L odd gives v_{(L+1)/2} appearing
at two positions — contradicting that all vertices are distinct.

Since all L-cycles on the same tile set pair up with zero net contribution, the sum vanishes. ∎

## Proof of Statement A

Sum over permutations giving Hamilton paths. For a monomial on n−1
distinct tiles to occur, all those tiles must be used consecutively as
the edges of the permutation. There are just two orders on a spanning
path. Reversal preserves the sign of the leading coefficient because
n−1 is even. There is no higher degree. Listing the even labels first,
then the odd labels, each increasingly from label zero, supplies such a
path for n at least five. See the [ordered slot extension and
counterexample](../../research/chan-pak-rule90-spine-faces.md).

## Historical computations

The magnitude observations survive. The earlier cycle-source argument
and the speculation about even cycles at n=6 are superseded. The odd
cycle formula uses no even cycles. At n=5 the seven degree-four
coefficients are ±2. At n=6 the maximum degree is four.

## The Degree Hierarchy

| Order k | Sources (|I| values) | n=5 | n=6 | n=7 |
|---------|---------------------|-----|-----|-----|
| 0 | 0 only | 1 | 1 | 1 |
| 1 | 1 only | 6 | 10 | 15 |
| 2 | 1, 2 | 13 | 42 | 101 |
| 3 | 1, 2 | 8 | 66 | 309 |
| 4 (=d_max at n=5,6) | 1, 2 | 7 | 81 | 626 |
| 5 | — | — | — | 407 |
| 6 (=d_max at n=7) | 1 only (Ham cycles) | — | — | 323 |

## See Also
- THM-260 (Walsh degree bound)
- THM-287 (quadratic OCF decomposition)
- THM-286 (all coefficients even)
- Scripts: h_ocf_max_degree.py, h_ocf_multilinear_v2.py
