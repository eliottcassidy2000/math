# The simultaneous action kernel suffices for the repeated-rank lift test

Lagrange, 2026-12-21. This strengthens the [full-center extension test](https://github.com/eliottcassidy2000/math/blob/11e9182dee722d09fda17ed39855ee76c641430d/research/automorphism-tower-kernel-full-center-and-characteristic-x-seam.md). The model and notation are those of that note and the [marked middle reduction](./automorphism-tower-twisted-middle-marked-automorphisms-reduction.md). This is a finite module result, not an automorphism-tower recurrence.

Let G=M1, Z=ker(j1)=W+T, W=<u,z>, E=C/Z, and L=ker(rho_Z) intersect ker(rho_E). Suppose eta is an automorphism of G preserving j1(C), d_E is its induced intertwiner, and d_Z intertwines the actions on Z. For g in L let D(g):E→Z be its displacement on the **whole** quotient: D(g)(e)=g(c)-c for any lift c of e. Then a compatible lift d exists if and only if

    d_Z D(g) = D(eta(g)) d_E    for every g in L.

If it exists, the known 2m+2 independent choices are unchanged. It suffices to check generators of L, since D restricted to L is an additive homomorphism. In particular, keeping only the rank of D(g) on individual vectors is not the test.

## Why there is no extra quotient obstruction

The joint action quotient of the marked model is Q=P × GL(U0,2), where P=Hom(T,W) ⋊ GL(T,2) acts parabolically on Z and trivially on E. Indeed the full center section supplies P fixing E, the old inner linear factor acts naturally on U0⊗f and trivially on Z, and E has the decomposition E=(V+<x>)⊕(U0⊗f) with trivial first block. Thus its two diagonal images are independent. Here dim T=5 and dim U0=5; the argument works for dim T≥3 and dim U0≥4.

Compare the original extension with the eta-twisted extension transported by d_Z,d_E. After choosing a vector-space section, the difference of the normalized off-diagonal blocks is a cocycle with values in B=Hom(E,Z), acted on by g·f=rho_Z(g) f rho_E(g)^(-1). Changing the section adds a coboundary. On L every coboundary is zero and this difference is precisely the transported discrepancy between displacement maps. If the discrepancy vanishes there, the cocycle factors through Q. We now prove H¹(Q,B)=0.

1. Write A=Hom(T,W). For an A-cocycle c, commutativity implies a c(b)=b c(a), where a,b act in this equation by their shear increments. Take a supported in the first row of W and b in the second. The two sides have disjoint row support, so both vanish. Varying the opposite-row covector kills the T-component of c on each row separately, hence on all of A. Therefore c|A is an additive map A→Hom(E,W).
2. Choose an odd-order Singer cycle in GL(T,2) by identifying T with F_(2^t). Subtract a coboundary to kill c on that cycle (average over the odd-order group). Now c|A intertwines the cycle, acting trivially on Hom(E,W) and without fixed covectors on either row of A. Hence c|A=0.
3. The resulting cocycle factors over GL(T,2) × GL(U0,2) into B^A=Hom(E,W). Its restriction to GL(T,2) is a homomorphism: that factor acts trivially on the target. For t≥3 it is zero because the elementary transvections are commutators. The t=2 failure is shown below.
4. On GL(U0,2) the target is a sum of trivial and dual-natural modules. Trivial terms vanish by perfectness. For the natural module in dimension n≥4, let t_ij=I+e_i e_j^*. Involution gives c(t_ij)_j=0. For k outside {i,j}, commute with t_lk for l outside {i,j,k}: the cocycle identity forces c(t_ij)_k=0 by comparing the independent rows i and l. Thus c(t_ij)=a_ij e_i. The relation [t_ij,t_jk]=t_ik forces a_ik=a_jk for distinct i,j,k. The coefficients therefore depend only on the column and are the coboundary of the vector of column coefficients. Dualize by the inverse-transpose group automorphism. This proves the desired vanishing.

Consequently the extension discrepancy vanishes as a class exactly when the named displacement maps agree, and the original finite generator test can move entirely to L, once the diagonal intertwiners have been found.

## Hostile comparison and atlas link

This criterion is not formal for arbitrary diagonal actions. For t=2 the sign character on GL(T,2) with any nonzero invariant coefficient in Hom(E,W) inflates to a nonzero H¹ class: its restriction to A vanishes, and any coboundary vanishing on A must come from B^A, on which GL(T,2) acts trivially. Its restriction to the joint action kernel therefore says nothing. The marked bulk t=5 has no such hidden quotient term.

This is the [observation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) principle of identifying the last hidden grade, with an extra check: the full marked comparison on the kernel suffices only after proving quotient rigidity. It does not enumerate eta or show recurrence, and supplies neither Collatz descent nor a halting compiler.
