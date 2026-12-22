# Completing the quadratic pure-triple signature: matching impossible, stars are norm conics

This closes the remaining matching case of [Riemann's quadratic saturation reduction](https://github.com/eliottcassidy2000/math/blob/79c4f734ca5e30d858d5e2ed2b413639e81c7a2c/research/riemann-erdos-five-site-quadratic-saturation-sign-graph-obstruction.md) and generalizes his [realizable star](https://github.com/eliottcassidy2000/math/blob/525f2df0c12d1453dce92d870b46cafcab875c4c/research/riemann-erdos-five-site-pure-triple-star-conic-belyi-abc.md). This resolves the formal degree-saturation signatures of the fixed quadratic-square reciprocal carrier. It does not price the arithmetic powerful-depth constraints and makes no higher global exponent claim.

Let F_i be pairwise coprime nonproportional real homogeneous binary quadratics, b_i=F_i², with pure-triple saturation: each triple omitting i has total degree two and no common quartet phases occur. By the cited signed-dual reduction the repeated-sign graph is matching or star. These triple phase divisors have pairwise disjoint supports, including multiplicities: if two distinct triples occurred at the same parameter, they would form a quartet.

## Matching is impossible

Relabel so the repeated pairs are (1,2) and (3,4). Individually normalize signs and order the face labels so that the four degree-two triple divisors are
A=F1+F2, B=F1-F2, C=F3+F4, D=F3-F4.
The complementary pair differences have the factorization
```
b1-b2=AB, b3-b4=CD,
b1-b3=λAC, b2-b3=μAD,
b1-b4=νBC, b2-b4=ξBD.
```
All four cross coefficients are nonzero scalars. This is simply the rule that an edge difference is divisible by its two containing triple divisors, both degree two. Subtract the first two cross equations and divide by A to get B=λC-μD. Subtract the other two cross equations and divide by B to get A=νC-ξD. Hence all four F_i lie in a common two-dimensional pencil. The ratio of the two independent generating quadratics maps the parameter projective line onto a projective line, and F_i are four fixed real linear forms there. Pure-triple saturation would require four distinct triple phases in that linear chart (one for each triple, no quartet), excluded by [Riemann's affine-square theorem](https://github.com/eliottcassidy2000/math/blob/23ca3b8313ff51777f4c0fba28159b73851640a1/research/riemann-erdos-five-site-affine-square-reciprocal-sharp-nineteen-twelfths.md). Thus matching is impossible, even allowing complex parameter phases.

## General star normal form

Relabel center as the 123 triple. Normalize signs so its three values match at both occurrences. Then F1=F, F2=F+aD, F3=F+bD with a,b nonzero distinct real constants, D the central phase divisor. The other three faces repeat the opposite signs, so their degree-two divisors, up to constants, are D1=2F+(a+b)D, D2=2F+bD, D3=2F+aD.

The mixed difference b4-b1 is a scalar times D2D3; hence F4²/D² = t²+λ(t+b/2)(t+a/2) with t=F/D. At the face D1=0, F4²/D²=(a-b)²/4, forcing λ=-4 (ab≠0). Therefore exactly
```
F4² = -3F²-2(a+b)FD-abD²,
[3F+(a+b)D]² + 3F4² = (a²-ab+b²)D².
```
This is a normalized Eisenstein norm conic, for arbitrary a,b, not only the symmetric case a=-b. Conversely any nondegenerate parametrization of this conic by homogeneous quadratics supplies the four forms, whose six squared differences are D times D_i or complementary products D_iD_j; direct substitution proves all four pure-triple phase degrees saturate. There are no common roots of any two F_i: if D=0 then F nonzero, and each zero F_i/D in {0,-a,-b} makes F4 nonzero by a,b distinct nonzero. Likewise D,D1,D2,D3 have distinct support, since t-values infinite,-(a+b)/2,-b/2,-a/2 are distinct. A phase cannot be quartet, because an unlisted fourth coordinate has distinct squared value there, by a,b,a-b nonzero. In particular, all fixed rational a,b admit a rational conic point since a²-ab+b²=((2a-b)/2)²+3(b/2)². Rational parametrization gives the complete geometric star family. As usual, exclude evaluations making an offset undefined or repeated.

Explicit asymmetric example a=3,b=8:
```
F1=-4u²-6v², F2=5u²-3v², F3=20u²+2v², F4=14uv,
D=3u²+v²,
D1=25u²-v², D2=16u²-4v², D3=u²-9v².
```
The differences b1-b2=-3DD3, b1-b3=-8DD2, b2-b3=-5DD1, b1-b4=D2D3, b2-b4=D1D3, b3-b4=D1D2. Six finite real phases at v/u=±5,±2,±1/3 and two complex conjugate central phases at v/u=±sqrt(-3). All 24 degrees are spent on the four triple divisors. Check the identity by expansion; no numerical premise is needed.

Arithmetic note: D1,D2,D3 split into six distinct rational linear factors while D is the positive Eisenstein norm. This creates a flexible prime activation problem rather than an affine sign impossibility. It does not assert that their values are powerful simultaneously; fixed squareclasses of any three distinct quadratic phase factors yield a genus-five multiquadratic cover (eight-sheet cover with six distinct inertia-two branch values), and all four yield genus 17. Faltings prohibits any fixed-class infinite family once three such independent conditions are imposed. This reinforces the difference between geometric saturation and arithmetic power depth.

Three archive lenses: [full signed tournament pencil](https://github.com/eliottcassidy2000/math/commit/1aeb87fe0beebf0d38eadd24acd4e34aed16014f) suggests testing whether every signed relation lies in a rank-two span; [rank-eight tree-or-pencil dichotomy](https://github.com/eliottcassidy2000/math/commit/2ff59af403739a78e834df9cea12aafaeb780126) distinguishes the matching collapse from the rank-three star; [signed Collatz resonance and Pell genus](https://github.com/eliottcassidy2000/math/commit/ad10738e2048c49b074d64ca997ad11e496fb463) motivates keeping the norm equation after the sign test instead of discarding its arithmetic.
