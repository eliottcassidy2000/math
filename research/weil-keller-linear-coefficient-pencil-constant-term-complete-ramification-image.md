# Planar Keller moving linear-coefficient pencils: an exact constant-term ramification image

22 December 2026. Extends [the previous pure-power moving-chart image](https://github.com/eliottcassidy2000/math/blob/3d52b8fb28ee8b0fd2a1991d5482a7fd3003ca85/research/weil-keller-moving-chart-pure-power-ramification-image.md), [Neményi's arbitrary-amplitude constant-base Kummer grade theorem](https://github.com/eliottcassidy2000/math/blob/830bcf001427e7bde80370743ff5a13312b6ed8e/research/nemenyi-keller-arbitrary-amplitude-kummer-grade-image-nonpure-binomial.md) and [moving affine chart constant-J obstruction](https://github.com/eliottcassidy2000/math/blob/fcdd1b5ce910d002888f459ad40e83c632bb575d/research/nemenyi-keller-moving-affine-chart-finite-pole-budget-classification.md). This time the amplitude and the additive base can BOTH be nonconstant, with nonpure H. Not a general Jacobian conjecture proof.

## 1. Full exact image for the monic moving linear-coefficient pencil

Work over C. Let u=L(x)y+M(x), L≠0, polynomials L,M. Take W(x) nonconstant and p(u) fixed polynomial of degree N≥2. Set P=p(u)+W(x)u. Define R(u)=(p(u)−p(0))/u and S=P−p(0). Then

```
Jx(P) = L(x) W'(x) · {F(W(x)): F∈C[Z], CT_u F(S/u−R(u))=0 as a polynomial in S}.
```

Here CT_u means the actual coefficient of u^0, treating S as independent. This is an exact linear image, not a conjectural rank bound or an ideal. The formula constructs every polynomial Q with {P,Q}=J(x).

Proof: On the chart L≠0 a polynomial Q gives G∈C(x)[u]. Dividing the bracket by L W' gives
```
u G_u − (p'(u)+W)d_W G = f(x),   d_W=(1/W')d/dx, f=J/(LW').
```
If G=Σg_j(x)u^j, compare the coefficient of u^(j+N−1), descending in j. The term with highest fixed derivative coefficient is a nonzero scalar times d_W g_j; all other terms involve strictly larger-index g_i and their derivatives, with coefficients in C[W]. Starting from the top, d_W g_j∈C[W]; integration and ker(d_W)=C imply every g_j∈C[W]. The displayed equation now gives f∈C[W], write f=F(W). This descent is important: there are no hidden rational chart poles or extra algebraic-integral solutions from C(x).

After rewriting in independent S,u (W=S/u−R(u)), G is a Laurent polynomial in u with coefficients in C[S], and the bracket operator becomes u∂/∂u holding S fixed. Its image has zero u-constant term. Conversely expand F(S/u−R(u)) into individual terms c S^k u^(l−k) where l,k≥0. If its constant term vanishes identically, divide every nonzero-exponent term by l−k (discard the canceled zero-exponent terms). This produces a Laurent primitive with the desired bracket. Substituting S=u(W+R(u)) makes every term c S^k u^(l−k)/(l−k) a genuine polynomial c (W+R(u))^k u^l/(l−k). Hence Q is polynomial in original x,y even when L has zeros. The kernel is exactly C[S]=C[P], because in C[S,u,u^−1] the Euler operator kills only u-independent terms. All mates differ from the constructed primitive by C[P].

One universal factor: specializing S=0 gives CT F(−R(u))=F(−p'(0)). Thus every permitted F has a root at −p'(0). The constant polynomial 1 never passes; more generally all image polynomials include this named factor along with LW'.

## 2. The shifted-power family and exact filtered rank transition

Take p(u)=(u−β)^N. For β≠0 the coefficients of R=(p(u)−p(0))/u are binomial coefficients times powers of −β, all nonzero. Define C_j(S)=CT_u(S/u−R)^j. Then
```
[S^k] C_j = binom(j,k) (−1)^(j−k) [u^k]R^(j−k).
deg C_j = floor((N−1)j/N).
```
Indeed the upper degree is immediate; every coefficient of R^m in its entire degree interval is nonzero, because each contributing product has the same power of −β and positive integer binomial weights. The degrees floor((N−1)j/N) hit every nonnegative integer, with exactly one duplicate step at each j≡1 mod N. Therefore the kernel on polynomials of degree≤m has dimension m−floor((N−1)m/N)=ceil(m/N). More strongly a triangular basis of kernel polynomials has one new monic element in each degree 1,N+1,2N+1,...: for a duplicate degree subtract the earlier first representative of that degree, then descend through all remaining CT degrees until zero. This gives actual coefficients and every mate by Section 1, no dimension-only inference.

At β=0 one has R=u^(N−1): C_j=0 exactly when N∤j, and the nonzero columns j divisible by N are distinct monomials. The kernel dimension is m−floor(m/N) and its basis is Z^j for j not divisible by N. Thus for N≥3 a nonzero shift changes the large-degree survival fraction from (N−1)/N to 1/N: it is an actual drop in the ramification image, not just a shifted critical point. At N=2 the two dimension laws coincide but the marked kernel polynomials differ.

For β=1,N=3 the first monic kernel members are
```
K_1=Z+3,
K_4=Z^4+30Z^3+216Z²−1215.
```
Both satisfy the exact CT gate and vanish at −3. A convenient universal first primitive for F=Z+p'(0) is
    Q=−W−R(u)−Σ_(l≥1) [u^l]R · u^l/l.

## 3. Nonconstant-amplitude and nonconstant-base separated chart

Let N≥3, a,β nonzero scalars, E,C0 nonzero polynomials with E nonconstant, D0 arbitrary. Consider
    P=E^N ((C0 y+D0)^N+a(C0 y+D0)) + β a E^(N−1).
Set t=E(C0 y+D0), W=aE^(N−1), u=t+β. Then P=(u−β)^N+Wu with L=EC0. The theorem above is an exact complete x-only Jacobian classification of this moving nonpure amplitude/base rail, including every possible rational-chart denominator. Unlike the constant-base case, the filtered image has only 1/N asymptotic density in its scalar argument degrees.

It has nonzero x-only Jacobians (take F=Z+N(−β)^(N−1)). Yet *none can be a nonzero monomial in x*, regardless of E,C0,D0: the mandatory factor W+N(−β)^(N−1) vanishes wherever E takes any of N−1 distinct nonzero complex values. A nonconstant polynomial E attains each such value, and at least two distinct x values occur, so at least one root is nonzero. This excludes every x^s, not only constant J=1.

Example: P=x³y³+x³y+x², u=xy+1, W=x². With Q=−W−3u²/2+6u−3 the bracket is 2x²(x²+3). So the new image is nonzero even though its monomial ramification spectrum is empty. For the same chart every other mate with x-only output comes from the CT kernel basis (and arbitrary addition of a polynomial in P).

## 4. Exact checks and archive routes

360 constant-term columns checked for N=2..7, β=0,1,−2, j=0..4N+1. All fit the degree or vanishing formulas; 150 kernel basis elements produced by exact integer fraction-free triangular elimination (divide common content only). For the 110 kernel generators of degree≤15, form the termwise Laurent primitive, clear denominators by lcm(1,...,Nj), substitute S=u(W+R), and compute u G_u−(p'+W)G_W directly as a bivariate sparse polynomial. All 110 identities match the scaled F exactly.

Three fresh historical motifs:
- [July THM-1530 toral nullcone extreme-weight constant-term proof](https://github.com/eliottcassidy2000/math/blob/33c96471c97fde55fb0b6b8b2f2edffae93b1188/01-canon/theorems/THM-1530-the-toral-nullcone-and-the-extreme-weight-lagrange-proof.md) turns a two-sided moment into the weight-zero Laurent projection. Here the single negative exponent carries the actual first integral; the vanishing CT is necessary AND sufficient for polynomial reconstruction, not just asymptotic moment vanishing.
- [Powered unequal Laurent poles' exact residue rank](https://github.com/eliottcassidy2000/abstract-structures/blob/c7de2b2cf04b87c15d2adbe12b4cb2411fc0d030/abstract-concepts/exponential-integral-powered-unequal-pole-exact-residue-rank.md) identifies genuine duplicate coefficients after power/residue grouping. Here the floor-degree coincidences identify exactly which new columns supply kernel basis directions.
- [Tournament disjoint-swap named triangular Smith basis](https://github.com/eliottcassidy2000/math/blob/2e1c8ebe0de44853f70629697491bfbfb7e9b6dd/05-knowledge/results/tournament_disjoint_swap_named_cube_smith_basis_all_arities_20261210.md) keeps the actual named leading wedge, not just total rank. Similarly the unique new leading scalar polynomial in each residue slot supplies a marked primitive; no unmarked dimension argument would give all mates.

Scope: P=p(u)+W(x)u with u moving affine in y; in the nonpure separated application the additive base must be affine in the normalized linear coefficient. Arbitrary nonlinear W coupled with several independent moving coefficients, and general planar JC, are not settled.
