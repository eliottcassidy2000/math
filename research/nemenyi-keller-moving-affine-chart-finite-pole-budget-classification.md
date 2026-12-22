# Moving affine charts and the finite-pole budget for separated Keller coordinates

2026-12-22. Extend [the separated toric mate classification](https://github.com/eliottcassidy2000/math/blob/b502824f760126835aa447752ffeac91cdb79dcc/research/heraclitus-keller-complete-separated-toric-mate-classification.md) from x^k y to *any moving affine chart* C(x)y+D(x). This allows multiple unrelated finite punctures, arbitrary multiplicities and translations that do not descend through the punctured chart.

**Theorem.** Over C, for P=B(x)+A(x)H(C(x)y+D(x)), A,C nonzero polynomials, B,D arbitrary polynomials, H a nonconstant polynomial, a polynomial Q with {P,Q}=1 exists iff A,C are constant and either degree H=1 or degree B=1. (D is unrestricted.) This is a strict larger separated family, not the planar Jacobian conjecture.

## 1. The coefficient-at-infinity and finite-pole budget

The case H linear reduces to P=B0(x)+K(x)y, K a nonzero scalar times AC. A highest-y coefficient q_n of Q solves nK'q_n−K q_n'=0, hence is a scalar times K^n. Subtract powers of P to reduce to Q(x), forcing −K Q'=1. Thus AC is constant, equivalently A,C both constant.

Suppose H nonlinear. Pick a critical point w0 of H with critical value h. Write F=B+hA, w=C y+D on the chart C≠0. If Q is polynomial, G(x,w)=Q(x,(w−D)/C) is polynomial in w with rational x coefficients and all its denominators are powers of C. The determinant of the change (x,y)→(x,w) is C, so
    {F(x)+A(x)(H(w)−h),G(x,w)}_(x,w)=1/C(x).
Absence of critical points forces F' nonzero with every root among the roots of C: at w=w0 the x derivative is F'. Let m=degree F≥1. Then the sum of the valuations d_α=ord_α F' over distinct roots α of C is exactly m−1, including zeros for noncritical roots.

Choose a formal inverse root w=ψ(z), H(ψ(z))−h=z^N, N≥2, ψ'(0)≠0. Write G(x,ψ(z))=Σ q_i(x)z^i and ψ'=Σ e_j z^j. The q_i are rational with uniform degree-at-infinity upper bound and uniform lower valuation bound at every root of C: only finitely many rational coefficients of the polynomial G in w are used. The exact first coefficient and recurrence on i=1+ℓN are
    q_1=e_0/(C F'),
    (i+N) F' q_(i+N)=e_(i+N−1)/C+N A q_i'−i A' q_i.
This is the two-ended recurrence, now simultaneously at every finite puncture.

At infinity let K=degree C, M=degree A. If M>m, the leading degree of q_(1+ℓN) is
    δ_l=1−K−m+ℓ(M−m).
The derivative multiplier Nδ_l−(1+ℓN)M=N(1−K−m)−M−ℓNm is strictly negative, and the derivative contribution outranks the forcing 1/C by (ℓ+1)(M−m)>0. Hence degrees diverge, impossible. Necessarily M≤m.

At a finite zero α of C put k=ord_α C≥1, d=ord_α F'≥0, v=ord_α A≥0. If v<d+1, the leading valuation of q_(1+ℓN) is
    ν_l=−k−d+ℓ(v−d−1).
The multiplier Nν_l−(1+ℓN)v is strictly negative because ν_l≤−k. The two derivative terms combine at valuation ν_l+v−1, below the forcing −k by (ℓ+1)(d+1−v)>0. Thus ν_l tends to −∞, impossible. Necessarily v≥d+1 at EVERY finite zero of C.

Now sum these genuine, disjoint divisor budgets. If C has r distinct zeros,
    m ≥ M ≥ Σ_(C(α)=0) ord_α A ≥ Σ_α (d_α+1)=m−1+r.
Consequently **r≤1**. This is the additional global obstruction: two moving-chart punctures already make the two-ended degree budget impossible. No assumption on the location, multiplicity or relative position of the roots, or on D, is needed.

## 2. One puncture and zero punctures
If C nonconstant there is exactly one root, translate α to zero, so C=γ x^k. Equality throughout forces A=a x^m and F=F0+f x^m (because F' has sole possible root zero). Then P=F0+x^m U(Cy+D), U nonconstant. If m≥2, both derivatives vanish at x=0 for all y. Thus m=1. On the punctured chart G is a Laurent polynomial in x and polynomial in w, even when D does NOT divide C. In the equation
    {x U(w),G(x,w)}=γ^(−1) x^(−k),
only the x^(−k) coefficient J(w) of G can contribute. It satisfies U J'+k U' J=γ^(−1). If J has degree j≥0 and U degree h≥2, the leading multiplier j+kh>0 and degree j+h−1≥1, impossible. No additional divisibility condition on J is required.

If C is constant, apply the polynomial affine change of y, and F' has no roots on all C², hence m=1. The infinity argument still forces degree A≤1 (including K=0). If A is linear, at its simple zero P_w=0 and P_x=B'+A'H(w) has a zero as H is nonconstant and surjective over C, contradiction. Therefore A constant. In the resulting separated sum B+A H(w) with nonlinear H, critical-point avoidance forces B linear, and a mate is Q=w/(C B'). If H linear and AC constant, Q=−x/(AC H') as already shown.

## 3. Smooth two-puncture non-coordinate example with nondivisible moving translation
Take
    P=x+(((x²−1)y+x)²−1)².
Here C=x²−1, D=x not divisible by C, H=(w²−1)², B=x,A=1. At C=0 the value w=x=±1 is critical for H, so P_x=1 and P_y=0. Off C=0, any vanishing P_w has P_x in the w-chart equal to 1. Thus P has no critical point anywhere. Nevertheless the degree budget at the two punctures requires degree A≥2, a contradiction. This demonstrates why merely ruling out critical points or replacing chart roots by a single toric radius misses a global obstruction.

## Three archive links
- [July two-edge TNC Newton polygon](https://github.com/eliottcassidy2000/math/commit/6aa19cc3fc452d78b3d5fe143192aa30043c9215) exchanges the small and large Puiseux branches through inversion; here the local Laurent valuation at each puncture and the global leading degree must both be paid, rather than reading one edge.
- [MRB exact power-free pole/filter budget](https://github.com/eliottcassidy2000/math/commit/ac27a59a6a53f667f243387bc6f6fcfdd2afc732) charges orders of genuinely distinct poles additively and no cancellation is allowed between the marked locations. Here each distinct zero α requires the extra unit in ord_α A≥ord_α F'+1. Distinct poles of a rational coefficient are not the MRB spectrum, but the additive budget mechanism is exact in both.
- [Divisor board's unique marked column thresholds](https://github.com/eliottcassidy2000/math/commit/6f13d1fb9b890e3cdd1a7ca277d3f675f0461591) retains individual prime-coordinate inequalities rather than reading a summed rank; the finite-root valuations here are analogous independent mandatory tests, all bounded by the single global degree.

The proof uses characteristic zero and algebraic closure. Over any characteristic-zero field the necessary conditions follow after extension to its algebraic closure, and sufficiency is given by the explicit polynomial mates. The method currently requires w affine in y and cannot be applied to arbitrary nonlinear changes of y without controlling the chart's extra branching and poles.
