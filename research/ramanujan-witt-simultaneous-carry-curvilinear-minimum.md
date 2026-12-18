# Simultaneous Witt carry: minimal lifts are one-parameter quotients

Use the [precision tower and one-coordinate carry](https://github.com/eliottcassidy2000/absolute-shtuka/blob/585e57c6be2006213c30032574eabcb60a2293ea/sources/heraclitus-witt-higher-precision-exact-tensor-carry.md), with m=p^r, r≥1, and H=K[y_1,…,y_d]/(y_i^(pm)). This is the ordinary probe multiplication dual to the product rule of the coefficient operator [D in M36453](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M36453.lean#L69-L78), not composition of Witt operators.

Consider a specified simultaneous carry c≠0:
```
f = Σ_i c_i D_(m e_i) + g,    g ∈ (K[y]/(y_i^m))*.
```
The old corrections may be genuinely mixed. Let the rank of the reduced carry be the rank of the pairing (a,b)↦f(ab) on the augmentation ideal M=(y_i), i.e. both legs exclude the constant probe. Fix x=y_j with a=c_j≠0. Then:

1. The reduced rank is at least m−1. Equality is possible **iff each c_i/a is an m-th power in K**. In particular over a perfect field every nonzero simultaneous carry can be compressed to m−1, independently of the number of nonzero entries.
2. If one asks for a K-linear choice of lifts that attains m−1 on each coordinate axis, the sharp rank for a vector supported on s coordinates is **s(m−1)**. No such linear choice simultaneously attains the individual minimum on a mixed vector, even over a perfect field.

## The rank test and classification

The pairing on all of H has radical I_f={u:f(uH)=0}, an ideal. Its rank is L=dim H/I_f. Since f(x^m)=a and f(x^m M)=0, split off 1 and x^m. Their two-by-two Gram matrix is [[f(1),a],[a,0]], and other augmentation vectors couple only to the first of these. Its inverse has first diagonal zero, so Schur complementation leaves the other positive-ideal block unchanged. The rank on M is therefore exactly L−2.

The elements 1,x,…,x^m are independent in H/I_f: for a relation with least index k having nonzero coefficient, pair with x^(m−k) and use f(x^m)=a and f(x^t)=0 for t>m. Also x^(m+1)∈I_f because every monomial divisible by x^(m+1) is invisible. Hence L≥m+1. At equality the quotient is exactly K[x]/(x^(m+1)). Each y_i maps to a polynomial with zero constant term, since y_i is nilpotent. If its linear coefficient is λ_i, then y_i^m=λ_i^m x^m because m is a p-power. Thus c_i/a=λ_i^m. In fact this also identifies the entire top-degree row: on monomials of degree m it is a∏λ_i^(exponent_i), and on larger degrees it vanishes. The minimal lifts are precisely the functionals factoring through such a quotient with f(x^m)=a.

Conversely, when the ratios are m-th powers, choose λ_j=1 and send y_i↦λ_i x in K[x]/(x^(m+1)). Take a times the coefficient of x^m after this substitution. Its pure degree-m coefficients are c_i; the other monomials of degree m have all exponents less than m and are old. This gives the claimed rank, with no hypothesis of perfectness except for existence of the roots.

## Linear sections cannot share this savings

For any linear section whose j-th axis has minimal rank, the classification forces its degree-m row to be purely D_(m e_j): every other linear coefficient λ_i is zero. The row vanishes above degree m. Consequently on an s-supported vector the degree-m row is the sum of s pure probes and there are no terms above degree m. In the pairing restrict to the positive powers 1≤k<m of each of the s supported variables, and order them by k. The block antidiagonal at exponent sum m is a diagonal s-by-s matrix with the s nonzero c_i, and the blocks above degree m are zero. Hence the rank is at least s(m−1). The bare section g=0 has only these entries in its reduced coproduct and so realizes equality (is optimal under the stated axis requirement).

In two coordinates and characteristic two at m=2, the mixed probe D_(1,1) turns the rank-two diagonal matrix of the bare sum into the all-ones rank-one matrix. It cannot be supplied by adding two individually optimal axis lifts. Direct matrix checks for (p,m)=(2,2),(2,4),(3,3),(5,5) give bare/one-line ranks 2/1, 6/3, 4/2, 8/4. Over K=F₂(t), c=(1,t) at m=2 has sharp rank two instead because t is not a square.

The [older Petersen pair chart](https://github.com/eliottcassidy2000/math/blob/20ed23a0d7bb7ea6c1542d827168c5f0fe08d5c1/05-knowledge/results/petersen_frieze_345_20261206/replay.js) is a broad structural parallel: named pairings can carry information that is absent from individually optimized charts. Here the actual dictionary is a multiplication pairing and its annihilator. This is a statement about these pure next-digit lifts and their old corrections, not all mixed next-digit marks or a Hopf comparison extracted from Lean. The next test is to price such genuinely mixed marks, or minimize the worst rank for linear sections without the axis-optimal constraint.
