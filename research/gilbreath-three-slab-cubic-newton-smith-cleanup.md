# Exact Smith obstructions for three cubic repair centers

For the [three-slab cubic saturation](https://github.com/eliottcassidy2000/math/blob/d7fad99a4d733ab075e1f53d1b4c44133b6dfcc3/research/gilbreath-three-slab-cubic-sharp-saturation.md), the first-grade leading jet columns are c(a)=(1,a,binom(a,2))^T. They generate a sublattice. Here is its exact quotient, including the parity dependence, rather than only its index.

Translate the first center to zero by a unimodular Newton translation; let the other two offsets be 0<x<y. Define
```
g = gcd(x,y),     h=g/gcd(g,2),     Δ=xy(y−x)/2.
```
Then the Smith invariant factors are (1,h,Δ/h), so the residue group is Z/h × Z/(Δ/h). Indeed, subtract the first column from the other two to split off its unit. The remaining 2×2 block has rows (x,y) and (binom(x,2),binom(y,2)), determinant Δ. The gcd of its entries is h: odd prime valuations match those in g because x and y already occur and binom(x,2) is divisible by the odd part of x; if g is even the smallest 2-adic valuation decreases by exactly one in the binomial row; if g is odd it cannot decrease. The Smith formula follows.

In particular equally spaced centers at 0,D,2D have quotient Z/D × Z/D² for odd D, and Z/(D/2) × Z/(2D²) for even D. The distinction matters for cleanup: if h>1 no **single** additional fixed stencil of any width can generate all missing classes, because after adjoining one generator at least one copy of each prime dividing h remains undetected. If h=1, one additional abstract generator is enough; this does not promise it fits an available physical slab.

For an exact usable address, eliminate the first coordinate by c(0). Let u,v be the remaining first-translate Newton coordinates, and choose α,β with αx+βy=g. A determinant-one column transform replaces the two nontrivial columns by (g,t) and (0,Δ/g), with t=α binom(x,2)+β binom(y,2). The target belongs to the interpolation lattice exactly when
```
g | u,   (Δ/g) | (v−(u/g)t).
```
The first residue and the second conditional residue are precise integer cleanup targets, not a claim that moment fitting or prime realization follows. As a simple design implication, choosing centers at g=1 removes one abstract defect without sacrificing macroscopic separation: consecutive gaps D,D+1 give g=1, whereas equal gaps yield two coupled residues except for D=1 or 2.
