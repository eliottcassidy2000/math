# Consecutive same-parity walk counts invert an isolated winding shell

[Hadamard's binomial collision](https://github.com/eliottcassidy2000/math/blob/2eed9b66cbddbf0ce3cd9bb26136b4fae00fd22e/research/hadamard-riesel-shear-binomial-square-root-delay.md) shows that the first winding count can hide even the number of shortest directions. The information lost there is exactly recoverable from successive same-parity counts if no fresh shells enter. The inversion is a rational Vandermonde system, not a search over shears.

For a lattice displacement of ℓ¹ length r, let j be its smaller absolute coordinate. At time r+2t its walk contribution is
```
binom(r+2t,t) binom(r+2t,j+t).
```
Indeed in coordinates x+y and x−y a grid step gives two independent sign choices. The required absolute terminal values are r and r−2j in some order. Divide out binom(r+2t,t) and (r+1)_(2t), with rising factorial notation. Each shell vector then contributes
```
binom(r,j) / Π_(u=1)^t [ z_j+u(r+u) ],    z_j=j(r−j).
```
The numbers z_j strictly increase for distinct j≤floor(r/2).

Suppose two shortest shells together use m distinct j-values, and no further nonzero vectors of the same parity and lengths r+2,…,r+2(m−1) enter either count. After subtracting the common zero-displacement term, equality of the m observations forces equality of the two shell angle multisets, with multiplicities. For the proof, take the difference, and multiply the column at z_j by Π_(u=1)^(m−1)(z_j+u(r+u)). The row at t becomes the values of a monic polynomial of degree m−1−t (the product over u=t+1,…,m−1). These rows are a triangular change of basis from the ordinary Vandermonde matrix in the z_j; hence invertible. One can also recover an unknown full shell from floor(r/2)+1 uncontaminated observations by including all possible j.

## Two observations already distinguish one versus two directions

A sharper low-multiplicity fact: after removing the per-vector factor r+2 at the second observation, plot
```
X_j = binom(r,j),         Y_j = binom(r+2,j+1).
```
These points, together with (0,0), form a strictly concave piecewise-linear chain. The first slope is r+2; each next slope is (r+2)(r+1)/[(j+2)(r+1−j)], strictly decreasing over the allowed adjacent pairs. Consequently any two lists of at most two shell directions, padding a missing direction by (0,0), having the same X-sum but different angle multiset must have different Y-sums: at fixed sum, strict concavity makes the Y-sum strictly increase as the two entries move closer. Directions are counted up to sign and the common factor two can be removed from both observations. Thus under a two-direction bound and with no new length-r+2 shell, those two moments pin down the shortest angle multiset, even when the first one collides. Hadamard's example allows a new length-r+2 direction and needs its separate accounting.

This is an exact local inverse for square-grid torus windings. It does not prove a universal walk-delay ceiling or a Riesel covering.
