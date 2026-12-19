# Nested lattice completions: the residual graph module gives the whole price curve

Extend the [rank-two lock penalty](https://github.com/eliottcassidy2000/math/blob/d1b9e6ce8833c90c12a0d2311456418bb957f793/research/cauchy-absolute-shtuka-partial-lift-nested-completion-penalty.md) to two blocks of any ranks over a DVR. Write G=E⊕F with a deep block E and weak quotient F. The full deep lift lattice is A⊂E. Weak eligibility above the projected lattice B⊂F is given by a graph C:B→M=E/A: a pair (e,b) is eligible iff e mod A=C(b). Assume A and B are full lattices, and the first plan keeps every deep direction and no weak directions.

Every optimal first completion has the same length length(M) and has the form

    L_phi = { (e,f) in E⊕F : e mod A = phi(f) },    phi:F→M.

This parametrizes them without choosing a lift of phi: an optimal completion intersects E in A and projects onto all of F. Inside this fixed completion the new eligible weak projection is K=ker(C-phi|_B)⊂B. Therefore the extra **full** nesting price, relative to reoptimizing without the lock, is exactly

    length I_phi,      I_phi = image(C-phi|_B)⊂M.

In particular the optimum can be nested without penalty iff C extends from B to F as an M-valued map. If one retains only r weak directions, the exact total length is length(M) plus the sum of the first r Smith lengths of K in F. These later optimal lattices, for the fixed first completion, can all nest: diagonalize K⊂F, choose an R-linear section F→L_phi (possible because F is free), and scale the chosen Smith basis directions in that section. Whenever the scaled projection belongs to K, its lift is eligible. Strong coordinates in A are retained throughout, so no further lock penalty occurs along this weak-only stage.

## Exact extendability count and separated slopes

Diagonalize B⊂F, writing B=⊕R pi^(b_j) f_j, and put c_j=C(pi^(b_j) f_j). A solution phi exists iff c_j lies in pi^(b_j) M for each j. The exact number of lock-free first completions, when this holds, is product_j |M[pi^(b_j)]|, since the values phi(f_j) are independent choices. Otherwise it is zero.

More generally choose an optimal first completion uniformly from all |M|^rank(F) choices. The residual generators c_j - pi^(b_j) phi(f_j) are independent uniform elements of c_j+pi^(b_j)M. For any subgroup H (an R-submodule suffices), the probability its obstruction module is contained in H is

    product_j |H intersect (c_j+pi^(b_j) M)| / |pi^(b_j) M|.

Möbius inversion on the finite lattice of R-submodules gives the exact distribution of I_phi by subgroup, and hence by length or abstract type. This retains the shared generation constraint, not just separate orders of the residual columns.

In a separated regime, b_j at least the exponent length of M for all j, the residual map is exactly C for every first completion. If also B=pi^b F, and the Smith lengths of I=image(C) are lambda_j padded with zeros to rank(F), the further partial quota r costs exactly r b plus the r smallest lambda_j. This follows from K⊂B with B/K isomorphic to I and uniform scaling from B to F. Thus the hidden residual module controls the entire price curve, even where all named weak Smith prices were originally identical.

For example let A=pi^2 E in rank two on both sides and B=pi^3 F. With C mapping the two B-generators respectively to e_1+ A and pi e_2+A, the residual lengths are 1 and 2; locked total costs at r=0,1,2 are 4,8,13, whereas independent costs are 4,7,10. Every first completion pays the same penalties 0,1,3. This is an integral linear-lattice calculation, not a Frobenius or arithmetic absolute-shtuka construction.
