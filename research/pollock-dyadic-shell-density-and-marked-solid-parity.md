# Positive-density seven-octahedral certificates in one dyadic chart

**Scope.** This is an elementary, constructive density calculation for **one equal-center chart**, not a new global bound for the seven-octahedral conjecture. [Brady's theorem](https://arxiv.org/abs/1509.04316) works for all sufficiently large targets using independently chosen pair centers; here the equal-center restriction buys a closed-form finite-window profile and a direct classification by the two solid center lattices.

## A unique scalar address and a bounded ternary shell

Write O(j)=(2j³+j)/3. For m=2^k (k≥1), put
```
N = 6 O(m) + O(t) + 4m s,     1 ≤ t ≤ 4m,     0 ≤ s ≤ (m−1)².
```
Since 3[O(t)-O(u)]=(t-u)[2(t²+tu+u²)+1], equality mod 4m is equivalent to t=u mod 4m. Thus **every target has a unique possible t** in this bank; then s is forced. This is a genuine lift rather than a comparison of two anonymous residue multisets.

If s is not 4^a(8b+7), the Gauss–Legendre three-square theorem gives s=x²+y²+z² (allow s=0). Each |x|,|y|,|z| is at most m−1. Pairing O(m+h)+O(m−h)=2O(m)+4mh² produces seven **positive** octahedral summands, including O(t). Conversely, in this bounded-s chart the three-square obstruction is exact. We do not classify s above the stated range where one could use larger total norm while keeping each offset small.

The Pythagorean trade (a,b,0) ↔ (c,0,0) for a²+b²=c² is an exact rewrite of six summands at fixed center and survives the seventh address. It is not a shell-connectivity principle: norm 9 has (3,0,0) and (2,2,1) in distinct components under these trades and signed permutations. The first admits no nondegenerate split (3 is not a sum-of-two-squares hypotenuse), while all pair sums for the second are 5 or 8. This repeats at 9·4^j: every representation is 2^j times one at 9 by reduction modulo 4, and moves scale back as well. Thus connectivity and positive representability should be tested separately.

## FCC/BCC: unshifted and named K₄ charts

In a three-square representation the number of odd coordinates is exactly s mod 4, read as 0,1,2,3. The rhombic dodecahedron is the FCC Voronoi cell (even total coordinate sum); the truncated octahedron is the BCC Voronoi cell (all coordinates of the same parity). These tests refer to the center lattices, not symmetries fixing a bounded cell. The exact surviving shell fractions per integer s are:
```
s mod 4       0       1       2       3
fraction     5/24    1/4     1/4     1/8
unshifted    both    neither FCC     BCC
mark 100     neither both    BCC     FCC
```
Here “FCC” and “BCC” mean only that one, and marked membership is *existence* of a representation in the named translate. For the marked BCC coset {100,011}, permutation puts the unique odd or unique even coordinate at the mark. Marked FCC wants odd parity weight. This is the old named directed-triangle attachment chart, but now its states have exact arithmetic weights: 3+1 orbit sizes are not shell probabilities. The exclusions in class 0 have total density 1/24 (quarter of 1/6), class 3 loses 1/8, and classes 1 and 2 lose nothing. More precisely, the count up to L in each class is its coefficient times L + O(log(2+L)), by summing the geometric progression of excluded valuations. In either chart using only the union of the two solids discards positive density.

## Explicit limiting count and a global elementary lower bound

Let B_m(y) count outputs of the above chart up to y m³. Uniformly on bounded y,
```
 B_m(y) / m³ = F(y) + O(1/m),
 F(y) = (5/6) ∫_0^4 clamp((y-4-(2/3)u³)/4, 0, 1) du.
```
Indeed, for each t the upper bound on s is the smaller of the cap and the target-dependent floor, and summing the preceding exact s census gives this Riemann sum at u=t/m. The normalized cap differs from 1 by O(1/m), O(t)/m³ differs from (2/3)u³ by O(1/m²), and 6O(m)/m³ differs from 4 by O(1/m²). Count errors are O(m log m), smaller than the O(m²) Riemann-sum error. The same formula holds by parity class with 5/6 replaced by the corresponding coefficient. The limiting support is [4,152/3]; the total leading chart count is (10/3)m³.

For arbitrary large X select the greatest power of two m with 6m³≤X, so y=X/m³ belongs to [6,48). For 6≤y≤8 one has F(y)=(5/32)(3/2)^(1/3)(y−4)^(4/3), hence F(y)/y is increasing and F(6)/6=5·3^(1/3)/96 >13/192. For y≥8, F is concave: its derivative is (5/24) times the length in [0,4] between the clipped cube roots ((3/2)(y−8))^(1/3) and ((3/2)(y−4))^(1/3), a nonincreasing length. A concave function lies above each chord, so on [8,48] the ratio is at least the smaller endpoint ratio. At y=48 the integrand is 1 for 0≤u≤39/10, giving F(48)≥13/4. Consequently the dyadic chart union alone represents at least (13/192)X−O(X^(2/3)) integers up to X. **This is a lower bound for this construction, not a claim that the others fail the conjecture.**

## Concurrent upgrade: stitch Gauss's full upper half into the global profile

[Gauss's exact FCC tetrahedron-plus-pair window](https://github.com/eliottcassidy2000/math/blob/7ea7e4a7914f25e15116f6f0d32eeea964799b0d/research/gauss-pollock-fcc-bcc-tetrahedral-window.md) fills every s in [m²/2,m²) at the *same* center and singleton. There is no new alias: the seventh address t is still unique. Use the centered construction for lower s and Gauss's window for the rest. With q=(y−4−(2/3)u³)/4 and C=clamp(q,0,1), the combined density profile is exactly
```
 F_*(y) = ∫_0^4 [(5/6) C + (1/6) max(0,C−1/2)] du.
```
Same O(1/m) error after normalization. It counts this explicit subbank only (before adding Gauss's extra optimally balanced reflection shells beyond m²). The extra term is the integral of a clipped ramp with its top at y=8 for u=0, so by the same cube-root derivative argument F_* is concave on [8,48]. For 6≤y≤8, F_*/y≥F(6)/6. At y=48, u≤39/10 already fills the entire clipped ramp, yielding F_*(48)≥(39/10)(11/12)=143/40. The endpoint ratio bound upgrades the global count to **(143/1920)X−O(X^(2/3))**, about 7.45% of all targets, using just one selected dyadic center per counting scale. It is an elementary certificate family, not an improvement to Brady's eventual-coverage theorem.

[Shannon's five-slot FCC chart](https://github.com/eliottcassidy2000/math/blob/4b2f698cf2ce02014bad52d207dc6ce9de2bc51b/research/shannon-pollock-fcc-hadamard-markoff-local-image.md) retains the genuinely cubic product and therefore is not subject to the binary-norm sparsity bound above. Its local image result is a reason to work there next rather than trying to repair the equal-center symmetric tetrahedral count with another parity projection.

## Why the literal five-slot transfer is sparse

For T(j)=j(j+1)(j+2)/6,
```
 T(m+x)+T(m−x)+T(m+y)+T(m−y)+T(t)
 =4T(m)+T(t)+(m+1)(x²+y²).
```
With |x|,|y|<m and t≤4m, only O(m³/√log m) outputs are possible by [Landau's two-square counting theorem, with historical source](https://webusers.imj-prg.fr/~michel.waldschmidt/articles/pdf/LandauRamanujan.pdf). Since the base is ≫m³ and the scales are dyadic, summing this over all scales up to X gives O(X/√log X). The loss is the **binary norm image**, not a numerical accident of FCC or BCC. This does not apply to split centers, unsigned cubic terms, a growing bank of centers at each scale, or general five-term representations. It identifies where a five-term construction needs extra freedom.

## Archive joins

- [Cauchy's named parity centers, planar sections, and Petersen routing](https://github.com/eliottcassidy2000/math/blob/main/research/cauchy-parity-solids-tournament-cube-petersen-routing.md): keep the translation mark rather than identifying the two observations. [Cauchy's six-point barrier](https://github.com/eliottcassidy2000/math/commit/685d8fc062581ec2ea256f915aaf72686a10d350) gives the rank reason three antipodal pairs appear.
- [June permutohedron / cut-state archive](https://github.com/eliottcassidy2000/math/commit/f22284c4100fe9f9a23169122e588acf11ce5143): the same truncated octahedron as an S₄ permutohedron describes a different observation. This note uses its BCC center lattice, not a claim that a permutation walk generates all shell points.
- [Weil's fixed-moment capacity](https://github.com/eliottcassidy2000/math/commit/5c940ef3dcb4f52cdf803f9d5ff4915980e4ffdc) concerns cardinality in one moment bank. The present profile keeps the unpaired residue and imposes a height bound; it gives actual positive witnesses and a macroscopic count, not a uniform maximum-gap result.
- [Berggren/Petersen collar](https://github.com/eliottcassidy2000/math/blob/393e3f4f4121556059e74e408ced9e92c11b9eb7/research/moore-platonic-3-to-5-and-marked-pythagorean-ports.md): a tree generating primitive right triangles supplies individual trades, but cannot imply connectivity on all ternary shells, as norm 9 and its dyadic copies show.

Sanity checks: for m=4,8,16,32,64,128, full chart sizes are 144, 1376, 12160, 102784, 847360, 6882816. These use the exact excluded set and verify injectivity by distinct outputs, not a claim of experimental necessity outside the chart.
