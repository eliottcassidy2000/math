# Exact rank on four-block sheet rings: local code dimension versus seam holonomy

2026-12-23. Rotation 195. Independent linear algebra strengthening the four-block ring bound in the source overview of positive-characteristic approximation. No claim of verifying the source's nontrivial tower construction or of disproving an approximation theorem.

Let X=X0 disjoint X1 and Y=Y0 disjoint Y1 be finite coordinate sets. Fix arbitrary linear subspaces U<=F^X, V<=F^Y. On each sheet put a grid of values, with each column lying in U and each row lying in V. There are t sheets but one quadrant crossing has twisted sheet index: label grid blocks A_i=X0×Y0, B_i=X0×Y1, C_i=X1×Y1, D_i=X1×Y0. Row constraints couple A_i,B_i and D_i,C_i using V; column constraints couple B_i,C_i and A_i,D_{pi(i)} using U for a permutation pi of the sheets. Let c(pi) denote its number of cycles.

Define u=dim U, u0=dim(U∩F^X0), u1=dim(U∩F^X1), and alpha=u-u0-u1. Similarly v, v0,v1,beta for V. The exact dimension of global compatible grids is
**t u v - (t-c(pi)) alpha beta.**
Equivalently the independently replicating component has dimension t(uv-alpha beta), and the one component requiring actual sheet transport has c(pi)alpha beta. This works in every characteristic and for arbitrary U,V, not just evaluation subspaces.

## Proof
Each projection of U onto X_i decomposes into the local supported U_i plus a port of dimension alpha. These two quotient ports are canonically isomorphic: a vector of U supplies its two projections, modulo the local supported vectors. Choose bases in both shores and a common basis of the quotient so every element of U has unconstrained local coordinates at X0 and X1 and equality of named port coordinates across shores. All unused coordinates of each projection are forbidden. Do the corresponding construction for V with beta paired ports. Coordinate changes are independent on X_i and Y_j; tensor them on each quadrant. A row-code constraint remains valid under the change of row basis, and a column-code constraint under the change of column basis, by linearity.

Now count by pairs of U and V coordinate types:
- Two local coordinates: they occupy just one quadrant per sheet, independently t scalars.
- One local and one port: equality across the one active seam couples two quadrants (possibly with sheet permutation), still t independent scalars.
- Two ports: equality crosses BOTH kinds of seams. Around four quadrants the scalar returns on sheet pi(i); there is one free scalar per cycle of pi, rather than per sheet.
There are uv total coordinate pairs, alpha beta of the last kind. The formula follows. It uses the same named port identification on every sheet; dimension alone would not enforce it.

## Evaluation-polynomial specialization and exact threshold
Let U be evaluations of degree <u on a+b distinct field points, with a points in X0 and b in X1, u<=a+b. A polynomial supported only on X0 vanishes at all b points of X1, so its dimension is max(0,u-b), and likewise max(0,u-a). Hence
alpha=min(u,a,b,a+b-u)
and similarly beta for V. A connected ring is one cycle of pi, giving dimension t(uv-alpha beta)+alpha beta.

For 64×64 equal half blocks of size32, degree16 both ways means u=v=17, alpha=beta=17. The dimension of the source's ring is therefore **289, exactly, on every connected cyclic sheet ring**, rather than the coarse 1024-point bound. A disconnected sheet permutation contributes 289 per connected orbit. At degree31 the same behavior gives 1024 exactly; at degree32, u=v=33, alpha=beta=31, so dimension is 128t+961. Thus the first rank-rate change has an exact additive 128 new coordinates per sheet. In general normalized nullity at large connected cyclic t tends exactly uv-alpha beta. This supplies the full finite-degree ramp, rather than an eventual bound only.

Verification: over F2,F3,F5,F7, all nontrivial bipartitions of prime-field coordinate labels by prefix lengths, sheet counts1..3, two fixed-seed degree choices per configuration. Constructed the actual linear equations in row and column polynomial coefficients with the quadrant twist and performed modular elimination. All 342 exact ranks agree. Coefficients are uniquely determined by values along each whole row or column because u,v<=field size.

## Connections
- Source 195 overview's 64-site polynomial ring, now an exact rank law rather than a point count.
- Shannon exact common linear observer register: https://github.com/eliottcassidy2000/math/commit/1d95b7eed55bd4c22f30b0915d6793e10266da16 . Local-supported and paired port parts are separated, and the one coupled product survives sheet monodromy.
- Previous two-port permutation transport: https://github.com/eliottcassidy2000/math/commit/57f0085b1493ce71e655b3f7c8c6e6f087541268 . Recursive gluing changes shared mode count according to actual permutations.
- Previous affine-star Pfaffian classification: https://github.com/eliottcassidy2000/math/commit/a1e660836836ad37859d39f0d1a57542dcfa883a . Alternating stars have one named shared factor; here paired projection charts have a literal common quotient.
- Previous abelian deck lamp repair: https://github.com/eliottcassidy2000/math/commit/31f9670d528551b78f32d7f692abef08ae58533f . Cycle count controls residual coupled rank, distinct from the minimum physical repair cost.

This formula holds for the specified ring covers, not arbitrary normal towers with trivial intersection, and does not give a counterexample to Lück approximation. The characteristic distinction in the source comes from other non-ring transport that is not modeled here.
