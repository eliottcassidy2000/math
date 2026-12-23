# 000064 — Moore even-boundary weighted spectral moment body

Source encounter: [pinned 000064](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000064-key-agreement-from-planted-clique), README opening scope only. Independent graph spectral moment inequalities, no clique-finding or cryptographic claim.

Continue [000063](https://github.com/eliottcassidy2000/math/commit/e6bd36f8cdd13c1587c4e89416d7e660e778207f). In the conditional minimum binary even-set equality geometry, untouched H has size N=d(d−3)/2, regularity b=(d−1)/2, girth≥5 and centered spectrum θ∈[−s−1,s], d=s²+s+1. Its cross incidence squared singular values are w(θ)=d−1−θ−θ²≥0.

**Exact weighted mean and variance:** weight the centered H spectrum by w, omitting zero weights. Its total weight is Z=b(N+b−1)=2b(b²−1). For Y=θ+1/2, the distribution has exactly mean0, variance d/4, support in [−R,R], R=s+1/2. This is an actual *cross-incidence mass* law, different from the ordinary spectral eigenvalue count.
Proof: excluding the constant eigenvalue b, the sums of θ,θ²,θ³,θ⁴ are −b, Nb−b², −b³, Nb(2b−1)−b⁴, using no 3-/4-cycles. Multiply by w=2b−θ−θ²; weighted first two raw moments are −Z/2 and Z(b+1)/2. Substitution gives the centered claims. At hypothetical57, Z=43848, V=57/4, R=15/2.

## Sharper pentagon and joint hexagon bounds
For any mean-zero distribution supported [−R,R] with variance V, nonnegativity of (R−Y)(Y+a)² and (R+Y)(Y−a)² optimized at a=V/R yields |m3|≤RV−V²/R. Also the covariance PSD bound for Y and Y² gives m4≥V²+m3²/V, while nonnegativity of (R²−Y²)(Y+a)² minimized over a gives m4≤R²V−m3²/(R²−V). All use actual finite spectral weights, not a presumed continuous distribution.

At d57 let C5,C6 be simple cycles of H. No triangles/squares implies tr H⁵=10 C5; tr H⁶=Nb(5b²−6b+2)+12 C6 (tree closed-walk count from five length-six Dyck patterns; simple six-cycles contribute exactly twelve directed starts). Expanding weighted centered third and fourth moments gives the exact identities
m3=(15168384−10 C5)/43848,
m4=(465032704.5−30 C5−12 C6)/43848.
Consequently
**1,166,932≤C5≤1,866,745**,
improving both sides of the earlier interval 1,102,475..2,056,168, and the curved joint bound
V²+m3²/V ≤ m4 ≤ R² V−m3²/(R²−V),
so in particular
429885792 ≤ 30 C5+12 C6 ≤ 456128820.
The curved condition is stronger than the final linear interval except at the center third moment. These are necessary conditions, not attained integer extremizers or existence results. The endpoint eigenvalues ±s-shift have zero weight, unlike multiplicity in the ordinary spectrum (the latter forces at least76 +7 modes from 000063).

At known d7 the untouched graph is Heawood, spectrum ±3 once and ±sqrt2 six times. Weighted mass excludes endpoints and gives Z=48, mean −1/2 before centering, V=7/4, exactly as formula. This separates the named singular-value mass from the ordinary spectral count, much as the peer's silver ratio vertex mass differs from token count.

Three prior roots:
* [Chorded Young staircase Gauss–Hamilton carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chorded-young-staircase-gauss-hamilton-and-collatz-carry.md): a variance budget should distinguish actual boundary density rather than index counts.
* [Relative-offset convex capacities](https://github.com/eliottcassidy2000/math/commit/ab4c81a0178174075030af41805f43efb68807c3): weighting by the number of physical preimages changes the probability measure; here singular squares are those weights.
* [Unit-coset moment / field Gram comparison](https://github.com/eliottcassidy2000/math/commit/40238e9d8926291ea5a093793889cb7f38c20729): the peer's exact DRT trace second moment gains a conditional Moore analogue with higher feasible moment body.
Also complements recent Moore random projection cumulants [peer 090](https://github.com/eliottcassidy2000/math/commit/ab3b3529798fc2c9d392fec19c2cef727aed5a57). No claim that moment body alone decides existence of Moore57 or of the binary minimum equality carrier.

Post-computation peer refinement: [Nemenyi's rational tests deleting the forced +7 atoms](https://github.com/eliottcassidy2000/abstract-structures/blob/3bf442b10593293068d484ea855a41312fd53d83/frontier/moore57-binary-grid-pentagons-quadratic-square-bounds.md) further improve the pentagon-only interval to 1,298,147..1,726,460. The joint pentagon/hexagon moment inequalities above are a complementary constraint, not a stronger pentagon-only claim.
