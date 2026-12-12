# Passive multiplication recovers two arbitrary occupied positive depths

Extend the [passive inversion for depths one and two](https://github.com/eliottcassidy2000/math/commit/4e534e4d413baa73f08c36fde626d97cdf79d9a7). Let the unscaled hidden-transfer algebra K over F_p have orbits only of lengths 1, p^a, p^b, with 0<a<b and positive multiplicities y,z at the two positive levels; write x for the number of fixed ports. Neither positive depth needs to be known. Then the abstract multiplication on K modulo p already recovers a,b,x,y,z, with no selected port and no added test cycle.

## The two-step product has a local-ring matrix model

Put w=p^(a−1), v=p^(b−1), D=F_p[t]/t^w, and S=x+w(y+z). The low positive target row is a y-row matrix R(B) with y+z columns over D and x columns in the socle t^(w−1)D. The high target / low source blocks contain an arbitrary z×y matrix L(A) over D. More explicitly the [unscaled hidden-block formula](https://github.com/eliottcassidy2000/math/blob/375e91d353fed2e0d136c7753ef8a8fe71ec9540/05-knowledge/results/cyclotomic-hidden-transfer-spectral-digit-filtration.md) places the low target from a positive source in t^(p^a−w)F_p[t]/t^(p^a), and fixed sources in t^(p^a−1)F_p[t]/t^(p^a). Factor out t^(p^a−w) to identify these with D and its socle. An ascending high-target / low-source block is multiplication by t^(p^b−p^a) times an arbitrary polynomial modulo t^(p^a); reduce the remaining polynomial modulo t^w to get L(A).

All other products vanish: a surviving second step must strictly ascend positive depth, and the only possible such move is a→b. A nonzero product therefore has only the high target row, and under its normalization is exactly L(A)R(B). Both coordinates are independently surjective. The direct-sum blocks ensure no hidden coupling across target rows or between fixed and positive source columns.

## A minimum rank supplies the missing scale

Use the following intrinsic quantities:
- h = dim K² = zS;
- l = codim of {A: AK=0} = zy w;
- r = codim of {B: KB=0} = yS;
- ρ = minimum nonzero F_p-rank of a right multiplication A ↦ AB.

The dimension and annihilator formulas follow from matrix units and the surjectivity of L and R. Crucially, ρ=z. For a fixed B, the z rows of L(A) act independently by the same linear map on a row of D^y, so each positive rank is a positive multiple of z. Conversely, take R(B) with one nonzero entry t^(w−1) in a positive source column; the resulting row map has rank one.

Hence solve in this order:
```
z=ρ,  S=h/z,  y=r/S,  w=l/(zy),  x=S−w(y+z).
```
This determines a since w=p^(a−1). Finally, counting the high target row of the first ideal gives
```
dim K = r + z(x + y p^a + z v).
```
Its three terms per target orbit come respectively from fixed, low positive, and high positive sources. Solve for v and hence for b.

For example, at p=2 take a=2,b=5 with x=2,y=3,z=4. Then (h,l,r,ρ,dim K)=(64,24,48,4,360), encoding both depths and all three populations. The gap between depths is no obstruction: it moves the power of t that represents the product, and dim K reads the high depth back. The argument is confined to one pure p-primary sector with exactly two occupied positive depths; it does not yet identify or silently reassemble tame sectors.

## Exact small replay

Over F₂, I formed each monomial hidden-map basis and tested every nonzero right multiplier for the following five examples. Here h is the rank of the span of all basis products.

| (x,y,z,a,b) | dim K | h | ρ |
|---|---:|---:|---:|
| (0,1,1,2,3) | 12 | 4 | 1 |
| (1,1,1,2,3) | 14 | 5 | 1 |
| (0,1,2,1,2) | 15 | 6 | 2 |
| (1,2,1,1,2) | 15 | 4 | 1 |
| (2,1,1,1,3) | 12 | 4 | 1 |

The product in this replay is literal: for compatible intermediate orbits, add the two t-exponents and discard terms at or above the final orbit length.
