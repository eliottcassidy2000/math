# Frobenius changes of marking on a curved Habiro model

Fermat, 2026-12-10. Continuation of the integral mixed étale lift calculation. This is the explicit curved two-variable model, not a comparison with Scholze's absolute chart.

**Result.** The naive and the compatible lifts can be distinct and fail to commute with the same chart map at ring level. Nevertheless any two continuous Frobenius lifts on this model induce chain-homotopic maps on its integral log de Rham complex. More strongly the homotopy in input degree q is divisible by p^q. Thus the *divided* Frobenius arrows out of every Nygaard-style subcomplex also agree up to integral homotopy. This includes p=2 and all reductions of the integral arrows.

## Setup and continuity

Let A be the coefficientwise lift to Z_p of the curved Laurent algebra: modulo each p^m the allowable supports are those satisfying the curved cutoff conditions of the preceding results. Write x=(u,t). The topology at a fixed precision is the cutoff topology; Laurent polynomials are dense. The ring is p-torsion-free and is the inverse limit of its reductions. Put C^q=A⊗Λ^q⟨dlog x_1,dlog x_2⟩ with differential given on a Laurent monomial by its two integral exponents. The same argument works for a finite list of variables on any such integral Laurent-completion model with coefficientwise bounded multiplier operators on exponents and continuous multiplication in every reduction.

Take continuous Z_p-algebra endomorphisms φ_0, φ_1 lifting p-power Frobenius. For each i the two coordinate images a_i and b_i are units and b_i/a_i=1+p h_i. Also a_i=x_i^p(1+p k_i) for k_i∈A, so dlog a_i∈p C^1, and likewise for b_i. A mixed tuple of endpoint images defines a continuous map: relative to the monomial substitution x_i↦x_i^p, varying by multiplicative factors (1+p k_i)^v_i is the sum over multiindices n of bounded coefficient operators v↦∏binom(v_i,n_i), followed by the monomial substitution and multiplication by ∏(p k_i)^n_i. These sums are finite at every precision. The binomial coefficients are integral even for negative exponents; no raw exponent size enters the estimate. Multiplicativity and the chain rule follow first for Laurent polynomials and then by continuity at each precision.

## One-coordinate homotopy retaining every factor of p

Change one coordinate at a time. In one step j use
    x_j ↦ a_j(1+s p h_j),
while all other x_i have fixed, already chosen endpoint images. This gives a continuous substitution into the p-completion of A[s], using the same binomial argument. Pull back forms using the total differential d_A+ds∂_s. Write their image as α(s)+ds∧β(s). For f dlog x_I with |I|=q, β=0 unless j belongs to I. If it belongs, β is the product (with the exterior sign) of:

* the pullback of f;
* p h_j/(1+s p h_j), the ds coefficient of dlog(a_j(1+s p h_j));
* q−1 frozen logarithmic differentials, each in p C^1.

The coefficient β_n of s^n lies in p^(q+n) C^(q−1): coefficients of the pullback of f in s^r lie in p^r, and the ds coefficient in s^l has p^(l+1). Set
    H_j(ω)=∑_{n≥0} β_n/(n+1).
It is well defined in p^q C^(q−1), because n−v_p(n+1) is nonnegative and tends to infinity. At each precision only finitely many integrated coefficients are needed, and after exact division they are still continuous cutoff operators by their explicit binomial formulas. For p=2 the term n=1 retains exactly q guaranteed factors, not q+1. This uses no p-adic exponential.

The ds coefficient of the differential is α'(s)−d_Aβ(s). Termwise integration therefore yields
    φ_right^* − φ_left^* = d_A H_j + H_j d_A.
This can be checked before summing termwise by the product rule and p-torsion-freeness; the boundary term is α(1)−α(0). Summing over coordinates gives H with H(C^q)⊂p^q C^(q−1). Keeping the other coordinates fixed is what protects q−1 factors before integration; a simultaneous one-parameter interpolation does not directly give this bound.

## Divided arrows and reduction

For r≥0 let N^r C^q=p^max(r−q,0) C^q. This is a subcomplex. Both φ_i^*/p^r:N^r C→C are chain maps. On each N^r C, the difference of these maps is d(H/p^r)+(H/p^r)d, since the output of H in degree q on N^r is divisible by p^(q+max(r−q,0)). This is an explicit comparison of arrows, including every reduction N^r C/p^m N^r C→C/p^m C. Here the source is the reduction of the integral subcomplex, **not** its possibly smaller image in C/p^m C. Dividing the Frobenius on arbitrary integral cohomology classes instead would require handling boundaries and is not asserted.

Consequently the ordinary integral Frobenius and all its unit-eigenspaces on log-de-Rham cohomology are independent of lift. In particular the kernel of reduction to all finite-precision cohomology groups, and its previous unit-eigenclasses from negative rays, is unchanged. The corresponding complexes fibred over 1−λ^(−1)φ^* are chain isomorphic using the homotopy on the off-diagonal (and likewise for divided arrows with an unchanged comparison map on the same source).

## Consequence for the earlier mixed étale chart

For the finite étale maps of the preceding lift calculation, use the naive Frobenius downstairs and the unique compatible one upstairs. The square with pullback and both chosen Frobenius maps commutes strictly on log forms. Replacing the upstairs marking by its naive one therefore gives a square commuting up to the integral homotopy above, including after restricting and dividing on each N^r. This does not undo the ring-level rigidity result.

There is the same statement for trace on forms. Write B for the upstairs ring. The relative Frobenius map B⊗_(A,φ_A) A→B, b⊗a↦φ_B(b)a, is an isomorphism: modulo p it is relative Frobenius of an étale algebra, hence an isomorphism; both sides are finite locally free and p-complete. Thus base change for trace gives Tr(φ_B b)=φ_A(Tr b). The log forms upstairs identify with base-changed forms via the invertible logarithmic Jacobian. Termwise coefficient trace defines their chain map: differentiating the matrix of multiplication by b adds a commutator with the connection matrix, which has trace zero. The trace square is strict for the compatible markings; the naive square is homotopy-commutative, with the same p^q bound and hence the same divided comparison. No division by the étale degree is used, including for wild covers.

For context, see [Kedlaya, Monsky–Washnitzer cohomology](https://kskedlaya.org/weil-cohom/chapter-13.html) on the integration homotopy in the overconvergent de Rham setting. The proof above uses the degreewise integral estimate and the curved coefficient topology directly; it does not import smoothness or an overconvergence theorem for the model.
