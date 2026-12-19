# A pinned Pollock family with quadratic integer parameter

[Hadamard's five-adic theorem](https://github.com/eliottcassidy2000/math/blob/aed63613885b111f7f3f5e61c6a727fbdaa311b8/research/hadamard-pollock-pinned-affine-five-adic-obstruction.md) excludes affine functions *of the cube root* when the singleton is pinned and the total index remains five times the root. The [rational-section extension](https://github.com/eliottcassidy2000/math/blob/48f91d9a114611839b7529d37f95fe8ab4888017/research/hadamard-pollock-no-rational-integral-pinned-section.md) excludes a fixed finite rational bank in that same variable. The obstruction is sharp in algebraic degree: a quadratic root parameter gives an explicit family with ≫√X roots up to X and five distinct positive pinned summands. This improves the order of growth over a single exponential Pell orbit; no claim about whether the numerical targets are new to the unpinned affine atlas.

## Construction

Write F(x)=(x³−x)/6, set Z=cm for c=1/10 in the pinned FCC equation, and encode the other coordinates by the binary form Q(x,y)=x²+y²+cxy. The exact requirement becomes
```
 Q(X,Y) = R m²+S,    R=97/300, S=5/3.
```
A vector v=(1/12,−17/30) has Q(v)=R. The seed is m₀=170, vector u=(−85,−42), Z=17, with shifted indices 115,140,183,242 and singleton 170. Put ℓ=B_Q(v,u)/R=5685/97, w=u−ℓv, δ=ℓ−m₀=−10805/97. Then w is Q-orthogonal to v. Define
```
 m(t)=m₀+A(t²−1),       A=−Q(w)/(2Rδ)=47929875/419234,
 (X(t),Y(t))=(m(t)+δ)v + t w,      Z(t)=m(t)/10.
```
The difference Q(X(t),Y(t))−R m(t)² is Rδ²+2Rδ m(t)+Q(w)t², constant by the choice of A and equal to S at t=1. This is the same two-axis comparison as in the affine obstruction, except the square of the moving intercept is now canceled by the quadratic motion of the root. It is not a polynomial chart in m itself: t²=1+(m−m₀)/A and w is nonzero.

## Positive integral lift

Take t=1+838468s for integers s≥0. Restoring the four shifted indices by m+(±X±Y±Z)/2 with an even number of minus signs, we get the following coefficient rows in increasing powers (1,s,s²); row m is also the singleton.
```
m   170    191719500    80375332863000
x1  115    113606320    64970060730925
x2  140    210444430    102478549400325
x3  183    153822620    50234583039375
x4  242    289004630    103818138281375
```
These rows were verified by direct integer polynomial expansion: their sum is 5m and six times the sum of their F-values is 6m³. All coefficients are positive. They are distinct for all sufficiently large s since their leading coefficients are pairwise distinct (the seed itself also has five distinct values). The strictly increasing quadratic m(s) gives asymptotic count X^(1/2)/sqrt(80375332863000) on these large roots, not positive density among all roots.

## Archive links

The [pinned nonpaired Pell witness](https://github.com/eliottcassidy2000/math/blob/7ce381bf4831b4dda40b1eade1950582823004b4/research/hadamard-pollock-nonpaired-pell-fcc-outside-affine-atlas.md) takes a different section of the binary norm equation. The present one keeps a rational direction at infinity and lets the root grow quadratically with the transverse coordinate. [Shannon's moving-singleton denominator obstruction](https://github.com/eliottcassidy2000/math/blob/dcf699ba838c93f4513180e6a5a2b641ff3351cd/research/shannon-pollock-shifted-cubes-no-fixed-fcc-ratio.md) remains intact: the singleton here is unshifted and the fixed ratio Z/m is allowed only on that side. In the [marked observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) the extra integral address is the second coordinate, not a choice of another residue representative of m.
