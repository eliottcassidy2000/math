# The critical square-to-cube threshold ratio in Erdős 367/935

Retain the [moving-threshold note's](https://github.com/eliottcassidy2000/math/blob/37ff7c9d1dc186275860e2f46c1be645798bf12b/research/riemann-erdos367-935-square-cube-moving-threshold-law.md) notation: P=∏ B₂(n+i), V=∏ B₃(n+i), over a fixed k-site window, with natural density taken first. Let A=P/V, the register of **exact exponent two**. The square-cube threshold ratio has a discrete transition, distinct from simply replacing log(T/U) by a bounded continuum scale.

**Fixed-ratio law.** For every c>0, if T/U→c and U→∞, then

    density(P≥T,V≥U) / density(V≥U)  →  F_k(c)
    F_k(c) = E_*[min(1,(A/c)^(2/3))].

Here the star law uses independent p-adic addresses tilted at p by p^(2E₃(p)/3). The entire exact-square register A has a proper (tight) law under this tilt. It is independent in the limit of V/U, whose tail is y^(-2/3) for y≥1. This reverses the selection in the [square-conditioned cubic law](https://github.com/eliottcassidy2000/math/blob/b9c752081fb49699532171d61a1d1a11c6a97712/research/heraclitus-erdos367-935-cubic-marks-inside-square-powerful-tail.md).

For triples the breakpoints of F₃ are **exactly the squares of squarefree integers**. At c=a the slope drops by 2 Pr_*(A=a)/(3a). In particular for 1<c<4 only the atom at 1 has crossed:

    F₃(c)=1−Pr_*(A=1)(1−c^(−2/3)).

For larger c, sequentially after taking the fixed-ratio limit,

    F_k(c) ~ 4 C_A c^(−1/2)(log c)^(k−1),

where C_A is the star-law tail constant of A below. After multiplying by the unconditioned cubic-tail constant, this agrees with the Euler-product constant in the interior power-law regime, but it does **not** assert unrestricted uniformity between the regimes.

## Selection on all cubes without losing the exact-square register

At each prime let A_p=p^(E₂−E₃), V_p=p^E₃ and use the pair (V_p,A_p). In the norm Σ |h(v,a)| v^(2/3), remove the k cube carriers by convoluting each local law with (δ_(1,1)−p^(-3)δ_(p³,1))^(*k). At p>k the leading cube term has weighted mass k(1−1/p)/p; it carries no exact-square mark and cancels to order p^-2. Higher cube terms are O_k(p^-4/3), and the exact-square atom has weighted mass O_k(p^-2). Small primes are finite by the bounded valuation of the other coordinates once one address is deep. Thus the signed correction over (v,a) is absolutely summable with weight v^(2/3).

The restored carrier gives m³ with mass d_k(m)/m³ and leaves A unchanged. Its tail has asymptotic C_base X^(-2/3)(log X)^(k−1), with C_base=1/[2·3^(k−1)(k−1)!], and the corresponding bound with 1+log X. Given a correction atom (v,a) replace the carrier threshold by U·max(1,c/a)/v. Divide by the carrier tail at U; dominated convergence in the weighted absolute norm gives the multiplier v^(2/3) min(1,(a/c)^(2/3)). Evaluating the p-factor at v^(2/3) and then normalizing produces exactly the tilted register law. This also proves total variation convergence of A, and replacing U by yU with fixed y≥1 proves independence of its limiting overshoot. The same argument applies to T/U tending to c by continuity, or by squeezing between neighboring fixed ratios.

For k=3, p²>3 at every prime, so at most one site has valuation ≥2 and the star-law coordinate A_p is either 1 or p². Its probability of being p² is

    w_p = 3(1−1/p)p^(-2) / E[V_p^(2/3)].

Every w_p lies strictly between zero and one, and Σ_p w_p<∞; the A_p are independent. Consequently every squarefree square occurs with positive probability and no other A occurs. Differentiating min(1,(a/c)^(2/3)) on either side of c=a gives the stated jump. Also Pr_*(A=1)=∏_p(1−w_p).

## How the critical profile meets the interior coefficient

At p>k, under the star law the only nontrivial A_p atom is p², of probability k(1−1/p)p^(-2)/E[V_p^(2/3)]. The denominator is 1+O_k(1/p). Removing k scalar square carriers therefore leaves summable corrections in an absolute norm weighted by A^(1/2+η) for small η>0. The finitely many small-prime A_p are bounded, since only exact exponent two is recorded. The standard square carrier gives
     
    Pr_*(A≥a) ~ C_A a^(−1/2)(log a)^(k−1),

    C_A = [2^(k−1)(k−1)!]^(−1) · ∏_p (1−1/p)^k E[V_p^(2/3) A_p^(1/2)]/E[V_p^(2/3)].

The identity F_k(c)=(2/3)c^(−2/3) ∫₀^c x^(−1/3) Pr_*(A>x) dx then yields F_k(c)~4 C_A c^(−1/2)(log c)^(k−1). Multiplying 4C_A by the unconditioned cubic tail constant, namely C_base ∏_p(1−1/p)^k E[V_p^(2/3)], gives exactly the interior constant: V_p^(2/3)A_p^(1/2)=P_p^(1/2)V_p^(1/6). No pointwise upper bound on consecutive products follows.
