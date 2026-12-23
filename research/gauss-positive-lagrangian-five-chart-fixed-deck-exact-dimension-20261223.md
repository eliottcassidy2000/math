# Positive Lagrangian five-chart deck: exact generic hidden dimension

Gauss, 2026-12-23. The finite-field and integral fixed-deck constructions show that rank compatibility or unimodularity does not price global transport. Here test a stronger possible repair: a genuinely positive ordered real Lagrangian chart, including *full symplectic isomorphism types of all four-card restrictions*. It still leaves hidden moduli. This is a real symplectic result, not an arithmetic existence theorem. For standard Maslov/cross-ratio context see [Non-commutative coordinates for symplectic geometry](https://daniele-math.github.io/Publications/Non-commutative%20coordinates%20symplectic.pdf).

**Theorem.** In R^(2n) with its standard symplectic form, consider the five ordered Lagrangians

    (G(0), G(I), G(T), G(U), L_infty),

where T and U are real symmetric, 0<I<T<U in the strict positive-definite order, G means graph, and T=diag(2,3,...,n+1) is fixed. All pairs are transverse and all cyclically ordered triples positive (maximal Maslov index, with the corresponding choice of sign convention). For n>=5, a generic fixed named four-card deck in this family has a local fiber, modulo the full symplectic isomorphisms preserving all five names, of dimension exactly

    (n-2)(n-5)/2.

In particular n=6 already has a two-dimensional family with identical every-quartet data, even inside the positive domain. The dimension lower bound holds at every smooth maximal-rank point merely by determinant identities, independent of the rank certificate below. Sharp generic equality is proved by a modular base witness and an eigenvalue insertion induction.

## 1. Positive geometry and quartet readouts

For symmetric A<B<C, shear y to y-Ax to reduce A to zero. Put P=B-A, Q=C-A. The symplectic shear (x,y)→(x-Q^(-1)y,y) sends G(Q) to infinity, G(0) to zero, and G(P) to graph of (P^(-1)-Q^(-1))^(-1), which is symmetric positive definite because 0<P<Q. A triple involving infinity similarly normalizes to a positive graph. Thus the stated strict inequalities ensure actual cyclic triple positivity and complementarity. No hyperbolic indefinite workaround is being used.

In a normalized quartet with the first two sides 0 and infinity, and third a symmetric definite graph, use a symplectic change diag(R,R^(-transpose)) to normalize the third to +I or -I as appropriate. Its remaining stabilizer is O(n). The fourth graph is symmetric, so its real eigenvalue multiset exactly classifies that ordered quartet once the third sign is fixed. These signs are constant in the positive five-chart domain.

The five quartet readouts may therefore be taken as the characteristic polynomials of T and four operators

    U,
    R=T^(-1)U,
    S=(T-I)^(-1)(U-I),
    Q=(I-T)T^(-1) U (I-U)^(-1).

They arise by the usual graph shears normalizing the first three retained plots. Each non-symmetric displayed matrix is similar to a symmetric operator by that definite normalization. In particular Q is the ratio of two negative-definite symmetric graphs: D=T(I-T)^(-1), E=U(I-U)^(-1), Q=D^(-1)E. Thus a characteristic polynomial determines its full similarity class. All four variable cards retain fixed signs of the triple. Consequently equality of these polynomials is equivalent to equality of the full marked symplectic quartet deck in the domain, not merely necessary.

A five-chart isomorphism must preserve the first four fixed charts, so in the original horizontal/vertical normalization it acts via a member of O(n) commuting with T. Since T has distinct eigenvalues, this is just the finite diagonal sign group. Dividing by it does not affect local moduli dimension.

## 2. FIVE independent determinant redundancies

Put a=det T, b=det(T-I) fixed; let c=det U, d=det(U-I), e=det(U-T). All are positive. Of the eight scalars det of each variable card and det(card-I), the entire bank is determined by c,d,e:

    det U=c,       det(U-I)=d,
    det R=c/a,     det(R-I)=e/a,
    det S=d/b,     det(S-I)=e/b,
    det Q=bc/(ad), det(Q-I)=(-1)^n e/(ad).

For Q-I multiply on the right by I-U: its product is R-I. Hence these identities are exact with correct sign. Each characteristic polynomial of degree n>=2 can be recorded by its two evaluations at 0 and 1 (equivalently these determinant values with known signs) and n-2 remaining coefficients: the evaluations are independent linear coordinates on the variable coefficients. Thus the entire variable quartet deck factors through 3+4(n-2)=4n-5 real smooth coordinates.

The domain U>T has dimension n(n+1)/2 and is open. At any maximum differential rank point the constant rank theorem gives a local fixed-deck fiber of dimension at least n(n+1)/2-(4n-5)=(n-2)(n-5)/2. Since the finite sign group does not remove dimension, the first forced positive-dimensional case occurs by n=6. Also all standard pairwise difference determinants in this graph chart are fixed along that fiber (T fixed, c,d,e constant; infinity has the trivial graph pairing). This is an exact equality of local determinant budgets, in addition to the local Maslov positivity and actual quartet isomorphism.

## 3. Exact generic rank: base n=5

One only needs an exact nonzero Jacobian minor at n=5. Work modulo 1009 with T=diag(2,3,4,5,6) and symmetric integer U:

    793 893 850 429 138
    893 144 318 905 479
    850 318 209 307 127
    429 905 307 117 626
    138 479 127 626 366

All inverses used below exist in this finite field. For each operator M in order U,R,S,Q, take traces tr(M^j)/j (j=1..5). These are equivalent to characteristic coefficients by Newton identities in characteristic 0 and modulo 1009 here. Let V=(I-U)^(-1), A=(I-T)T^(-1). The matrix gradients with respect to U are respectively

    U^(j-1),
    R^(j-1) T^(-1),
    S^(j-1) (T-I)^(-1),
    V Q^(j-1) A V.

Indeed dQ=A V (dU) V, and trace is cyclic. For a symmetric variable U_ab use the sum of both off-diagonal gradient entries, or just the diagonal entry when a=b. Number rows 0..19 in operator then exponent order, columns in lex order (a,b), a<=b. The 15 rows

    0,1,2,3,4,5,6,7,8,10,11,12,15,16,17

have determinant 639 mod 1009 (exact Gaussian elimination). This is a nonzero minor of a rational Jacobian, so the corresponding real rank is generically at least fifteen. It is exactly fifteen by the previous upper bound. Although the displayed modular matrix does not have to lie in the real positive domain, a nonzero rational-polynomial minor cannot vanish on that nonempty real open domain. Thus the base rank is also attained generically within U>T.

## 4. Induction: inserting one large diagonal site gives FOUR new reads

Suppose the generic rank at size N>=5 is 4N-5. Fix old T0=diag(2,...,N+1), append t=N+2 and a large real u>t:

    T=diag(T0,t),  U=[ U0  x ; x^tr  u ].

At x=0 each of the four spectra consists of its old N eigenvalues and one new simple distinguished eigenvalue. Choose U0 generically so the old eigenvalues are simple and all four distinguished eigenvalues are separated from the old spectra. For each of the four new eigenvalues ρ_j(u), its equation can be written, by Schur complement of the old block,

    u - f_j(ρ) - x^tr (U0-D_j(ρ))^(-1) x = 0.

Here D_j(ρ), f_j(ρ) are the old diagonal and new last entry respectively of the following diagonal function of T:

    j=0:  ρ I
    j=1:  ρ T
    j=2:  I+ρ(T-I)
    j=3:  ρ (T^(-1)-I+ρ I)^(-1).

The first three follow from the relevant generalized eigenvalue pencils. For the fourth, Q=A U(I-U)^(-1) has characteristic equation det[(A+ρI)U-ρI]=0 with A=T^(-1)-I; multiply by the invertible diagonal (A+ρI)^(-1) near the distinguished root. At x=0 the new roots solve f_j(ρ_j)=u and all f'_j(ρ_j) are nonzero.

Write M_j=(U0-D_j(ρ_j))^(-1). At x=εv, the new eigenvalue derivative rows after multiplying by f'_j(ρ_j) have derivative in u equal to 1+O(ε²), in x equal to -2ε M_j v+O(ε³), and in the old U0 variables O(ε²). These expansions follow directly by implicit differentiation of the displayed Schur equation; old simple eigenvalue functions are smooth and their derivatives with respect to x are O(ε), by block-diagonalization at ε=0.

It remains to show the three differences (M_j-M_0)v, j=1,2,3, independent on three chosen old coordinates. This is a nonempty Zariski-open condition on symmetric U0 for suitable fixed v,t,u. To witness it, take v with entries 1 on three distinct old coordinates and zero elsewhere and first take U0 diagonal. If t_i is one such old T0 diagonal value, the four D_j entries at the distinguished roots are

    u,   u t_i/t,   1+(u-1)(t_i-1)/(t-1),
    z/(z+(1-t_i)/t_i),  z=(t-1)u/[t(u-1)].

Since t>t_i>1, for sufficiently large u all exceed t_i and are distinct: the first three grow with strictly decreasing positive slopes; the last tends to a finite value >t_i. Choose the first selected diagonal entry of U0 extremely close to its j=1 entry, the next to its j=2 entry, and the last to its j=3 entry, without hitting any exactly. The 3x3 difference matrix has a separately unbounded diagonal and bounded offdiagonal entries, hence nonzero determinant. Other old coordinates can be chosen generically with U0>T0 and to avoid all spectral collisions. The resulting rational determinant condition, the old full-rank condition, and the simple/separated spectrum conditions are nonvanishing polynomial conditions. Their finite intersection is dense in the real open positive domain. Choose U0 there (not necessarily diagonal).

Use any independent 4N-5 old spectral readouts at that U0, with a nonsingular Jacobian in the corresponding old coordinates. At ε small their minor remains nonsingular. Append the four new root functions and columns u, x at the three selected coordinates. Eliminating old columns changes their last four columns by only O(ε³) in x and O(ε⁴) in u, because their old-coordinate derivatives are O(ε²), whereas the old rows' x derivatives are O(ε) and u derivatives O(ε²). After subtracting the first new row from the other three, the leading determinant is a nonzero multiple of ε³ times the witness difference determinant. Thus the Jacobian rank increases by four. This proves rank at least (4N-5)+4=4n-5 at n=N+1; the determinant redundancies give the matching upper bound. Induction completes the exact generic dimension claim.

Independent finite modular tests with diverse symmetric U and the same T saw ranks min(n(n+1)/2,4n-5) at every n=2,...,16, consistent with the argument. The induction, not a numerical extrapolation, proves all n>=5. The generic fibers here are local smooth real fibers; no rational/integral point density on them is asserted.

## Archive geometry and scope

- [A coherent pentagon and moving Hurwitz fiber in one Neményi isothermal net](https://github.com/eliottcassidy2000/math/commit/438bdd3815b39b8e291d43bc55f5a4da7af67fe4): all bracketings can retain fixed endpoint tensors while a genuine real marked fiber moves. Here the movement persists even under all positive ordered quartet equivalences.
- [Named Witt Loewner divided differences](https://github.com/eliottcassidy2000/math/commit/efc72cbf1523cef13f29fc83b186064ca8052a38): named rational divided differences and the diagonal correction distinguish actual information from the marginal rank. The Schur insertion here computes the missing derivative directions exactly.
- [Integral cycle-gluing determinant budget](https://github.com/eliottcassidy2000/math/commit/cab9da4dae09c853cdcdadde89f96a55dff92f4e): determinant factors carry an exact quotient metric but are not complete gluing data. Here every pair pairing determinant and every quartet comparison can be fixed while an n-dependent real family remains.

The real positive result complements the seminar's unimodular integral fixed-deck constructions and explicit genus examples. Local Maslov positivity is not the global section estimate or Weil-style intersection positivity needed for absolute shtuka. The result shows precisely why a global comparison datum remains necessary even after a serious positivity condition, without claiming a contradiction to any proposed arithmetic theorem.
