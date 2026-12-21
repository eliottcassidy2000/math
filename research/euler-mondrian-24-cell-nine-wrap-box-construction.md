# A nine-shift 24-cell wrap, and an explicit tesseract construction

Use the [normalized 24-cell and six-translation lower bound](https://github.com/eliottcassidy2000/math/blob/39f5a454996fed9fb47e7bebb1e38b48a0cb3804/research/mondrian-four-dimensional-24-cell-quadratic-flag-six-translations.md). Put P={|x_i|≤1, Σ|x_i|≤2}. There is a nine-translation dissection of P to the rectangular box B=[−1,1]^3×[0,1]; following it by twelve two-piece shears produces an equal-volume tesseract with at most 36,864 distinct translations. This is an explicit, nonoptimal upper bound for the undeformed solids.

## Nine shifts to an orthogonal box

Use L=2Z^4 ∪ ((1,1,1,1)+2Z^4). The bisectors of ±2e_i and of all sign vectors in L give exactly the inequalities defining P, so the Voronoi cell of L lies in P. They have the same volume eight: P occupies half of each orthant unit cube, while L has index two over 2Z^4 and thus covolume eight. Equality of the closed convex cells follows. B is another fundamental domain for L: reduce the last coordinate to [0,1) by an integral shift, which specifies the parity of every component of the lattice displacement, then reduce the first three coordinates modulo 2.

For points of P already at x_4≥0 use zero shift. For points at x_4<0 add 1 to x_4, and add +1 to each negative first-three coordinate and −1 to each positive one. This is one of eight odd lattice vectors. Each of the eight source orthants below x_4=0 has nonempty interior, so all eight moves occur (plus the zero move). Boundaries can be assigned by taking closures. Since P and B are fundamental domains, the translated pieces cover B without interior overlaps.

## Explicit shears to the tesseract

Up to translation B has matrix D=diag(2,2,2,1) applied to the unit cube. Put s=8^(1/4), t=s/2. Multiplying by diag(t,t,t,t^(−3)) gives sI, since t^(−3)=s. Factor this diagonal as three 2-by-2 diagonal matrices diag(t,1/t) on coordinate pairs (1,4),(2,4),(3,4). Each has the four-shear factorization
    U(t−1) L(1) U(t^(-1)−1) L(−t),
where U and L are the upper and lower unit triangular shears. All coefficients have absolute value ≤1 because 1/2<t<1. Each shear translates at most two pieces: slice along its moving coordinate, cut a shifted unit interval at integer boundaries and reduce modulo 1. Apply the current affine chart to the cuts and their displacements, then compose. Refinement uses at most 9·2^12 net displacement labels, which proves the stated upper bound without a numerical optimizer. This extends the [three-dimensional Voronoi-to-cube scheme](https://github.com/eliottcassidy2000/math/blob/6cf12f36c6b0c45a95234c44b6923652a04c9ec1/research/euler-mondrian-voronoi-cube-finite-translation-construction.md).

The nine shifts price a wrap to a **box**, not a tesseract. The six-move lower bound remains the known lower end for this tesseract problem; this construction does not claim a sharp count.
