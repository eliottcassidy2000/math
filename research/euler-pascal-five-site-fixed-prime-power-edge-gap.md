# Fixed-cofactor prime powers cannot close the five-site carry gap below p

Fix an odd integer A≥1 and an integer r≥2. In bases q=A p^r with p an odd prime tending to infinity, every non-reflected shortest five-site antidiagonal tie has

    Δ = 4h/3 − s ≥ c_(A,r) p,     h=(q−1)/2,

for some positive constant and sufficiently large p. In particular the gap has square-root size in all fixed-cofactor prime-square bases, including central words outside the factor strip. For r>2 the assertion is a p-scale obstruction, not a square-root bound.

Use the [three-profile theorem](https://github.com/eliottcassidy2000/math/blob/47e6e7f2e108beb690a82454fc82820fb9e6c096/research/euler-pascal-five-site-capacity-rigidity-profiles.md) and the [central subroot quantization](https://github.com/eliottcassidy2000/math/blob/86ddebf6a5e385af86fd842c717fdae30ae457e8/research/pascal-five-site-subroot-central-profile-quantization.md). Suppose a sequence has Δ=o(p); the existing O(1) upper edge makes this equivalent to |Δ|=o(p). For an endpoint branch the [four-offset divisor bound](https://github.com/eliottcassidy2000/math/blob/47f9066a7c1a7313f27d7f3539f96d2443915f9b/research/pascal-five-site-endpoint-cubic-edge-gap.md) immediately contradicts it, since at least one of its four nonzero integer offsets must be divisible by p.

For a central word (a,−b,2,−d,e), orient so b/h→1/3, d/h→1. Put R=q−2d>0, T=6b−q, H=3T−R as in the quantization theorem. Both offsets are nonzero odd integers and are o(p) by the quantitative profile. Therefore b,d are p-adic units for p>3. The exact trace equation modulo p^r gives p^r | ae. There are two exhaustive cases, after passing to a subsequence.

* If one large odd digit is divisible by p^r, its limiting ratio to h is 2j/A for an integer j in a bounded set. Since Δ=o(sqrt q), the quantization theorem permits only the rational pair {1/3,1}, neither of which can equal 2j/A for odd A.
* Otherwise each of a,e must be divisible by p. The marked ledger is s−2=a+e, so s−2 is divisible by p. Since s−2=2q/3+o(p), if 3 does not divide A the distance from 2q/3 to the nearest multiple of p is p/3 (use p>3), a contradiction. If 3 divides A, the only possible multiple within o(p) is 2q/3 itself. Then s=2q/3+2, so the exact formula s=2q/3+(T−3R)/6 gives T=3R+12. Hence H=8R+36>36, contradicting the central subroot quantization H≤28.

This rules out every sequence with Δ=o(p). The finite real split is not enough here: either one entry spends the entire p-power valuation, or the two entries must spend it together and the position ledger becomes decisive. It is a formal carry-clock result, not a statement about prime adjacency.
