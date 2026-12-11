# The outer Kummer failure edge and the exact eligibility scale

2026-12-11 · Kaczynski. Builds on [Hadamard's arithmetic transfer](https://github.com/eliottcassidy2000/math/commit/327ca77dbd9376246abe239cd31d16db9a493458), [Euler's eligibility saturation](https://app.slack.com/archives/C0CR5PHT4LR/p1797020597414689) and [critical crossover](https://app.slack.com/archives/C0CR5PHT4LR/p1797020583741859). The transfer edge and the outermost observable failure marks come from the **same** exact saddle score, with different logarithmic shifts. The hard budget includes all odd failure primes; the maximum statistic below is explicitly restricted to a polynomial window in the scale parameter.

Sample primes p in [X,2X], p=5 mod 8. Let I_q be the indicator that the odd prime q divides (p−1)/ord_p(2), let w_q=(log q)/q^α, and let B=Σ_q w_q I_q. Set L=log z and α=β_z/L, with β_z→β>0. Use the exact saddle K′(t)=u in the independent model with Bernoulli parameters ρ_q=1/[q(q−1)], where u=Σ_(q≤z) w_q (odd primes only). Write t→t_c>e, k=log t, k_c=log t_c, s_0=k/α, Q=e^s_0, and j_0=k_c/β. Write τ²=t²K″(t). The assertions apply to the broad phase β>1/2 and the full fixed-b critical crossover β_z=1/2+b/√L. They also apply to any of the subcritical saddles with t_c>e and the existing bulk LLT.

**Arithmetic range.** The bounded-frequency moment transfer, sharp tail prefactor and Exp(1) overshoot hold whenever Q=o(log log X). More precisely, with the existing small-divisor cutoff D=(log X)^δ, δ=1/100, it suffices that
     
    limsup Q/(log log X) < δ β j_0 sin(π/k_c)/(e π).
     
At the critical crossover the exact new sufficient o-range is
     
    Q = z^(1+log(2)/β_z) L^(−1/(4β_z)) I(b)^(−1/(2β_z)) (1+o(1)),
    I(b)=∫₀∞ exp(−2by−3y²/4)dy.
     
In particular, at b=0 this allows z^(1+2 log 2)/√log z=o(log log X), including the log-power endpoint and its square-root log gain.

**Outer point process.** Define
     
    m=s_0−log(k s_0)/k,     Y_q=k(log q−m).
     
Fix any J>j_0. Conditional on the actual full event B≥u, the point measure Σ_(q≤z^J) I_q δ_(Y_q) converges vaguely to a Poisson process of intensity e^(−y)dy. Its maximum (with empty maximum −∞) converges to the standard Gumbel law exp(−e^(−y)). The process and its maximum are asymptotically independent of the microscopic excess t(B−u), which converges to Exp(1). No assertion is made here about the largest failure prime without the polynomial cutoff. In particular this is not an argument for Artin's primitive-root conjecture.

## 1. Eligibility product at its natural scale

Put ν=c/L, with fixed 0<c<β. The Rankin eligibility envelope for the real tilt is
     
    P_ν=∏_q [1+(e^(t w_q)−1) q^ν/(q−1)].
     
Its precise logarithmic scale is
     
    log P_ν ∼ (Q/s_0) A(c),   A(c)=π e^(c/β)/sin(π/k_c).
     
Indeed write s=log q=s_0+h. For bounded h, the eligibility odds tend to e^(c j_0) exp(−k_c h) because d/ds[t s e^(−αs)−s] at s_0 equals −k. The PNT in fixed multiplicative intervals gives the limiting integral of e^h log(1+e^(c j_0−k_c h)) dh times Q/s_0. With x=e^h, integration by parts gives ∫₀∞ log(1+a x^(−k_c))dx=π a^(1/k_c)/sin(π/k_c), using k_c>1.

Here is domination for that localization. In |h|≤εL the log-odds slope is bounded, and on its positive half it is less than −1−η for some η>0. On the negative half the logarithm grows at most linearly in 1+|h|; PNT unit log-interval upper bounds then give integrable majorants on both halves. Farther left there are O(Q e^(−εL)) integers and each log factor is O(L). For s_0+εL≤s≤J′L, with fixed large J′, the PNT upper bound and log(1+x)≤x give an exponential saving because t s e^(−αs) is strictly decreasing to the right of s_0 (k_c>1). Use fixed-unit intervals, where its derivatives and e^(νs) are uniformly bounded on this compact s/L range. For s>J′L, t s e^(−αs)≤ε′L with ε′ as small as desired. Bound e^(t w_q)−1 by t w_q e^(ε′L) and sum over integers against q^(−1+ν). The result O(z^ε′ L²) is negligible.

For the joint process, multiply the exponential at q by a local multiplier ψ_q∈[0,1] whenever I_q=1. Take either ψ_q=exp(−f(Y_q)) for a nonnegative compactly supported f, or ψ_q=0 on Y_q>x and q≤z^J for the void test; elsewhere ψ_q=1. At bounded complex frequency ω the coefficient is ψ_q exp((1+iω)t w_q)−1. Its modulus is at most (e^(t w_q)−1)+2 for q≤z^J. Adding the 2 increases log P_ν by at most O_J(log L) by Mertens' bound. For q>z^J use modulus ≤√(1+ω²)(e^(t w_q)−1); the affected logarithm of the product is o(Q/L) by the right-tail bounds just proved. Thus the same leading **upper bound** for the eligibility product holds at every fixed frequency band, including the void test. It also holds for bounded real exponent perturbations on the bulk if needed for the existing bulk profile estimates: that support lies a fixed polynomial distance below Q.

Apply the existing three-range divisor proof. For d≤D the [repo's relative small Kummer estimate](https://github.com/eliottcassidy2000/math/commit/1859fba0cd37a00fa3197c7b9b1acc94c3609807), using [Lagarias–Odlyzko](https://aareyanmanzoor.github.io/assets/articles/lagarias-odlyzko.pdf), beats the absolute coefficient sum by any fixed inverse power of log X. Indeed that sum with model densities is bounded by P_ν up to negligible terms, so its logarithm here is O((log log X)/L). For D<d≤X^(1/3), Brun–Titchmarsh and Rankin give an absolute error O(P_ν D^(−ν)). For X^(1/3)<d≤2X use O(log X/d) for eligibility, giving O(log X P_ν X^(−ν/3)). The independent model's omitted terms are bounded the same way, without the extra log X. The middle terms decay like exp(−Ω(log log X/L)) if
     
    limsup Q/(log log X) < δ c j_0 sin(π/k_c) e^(−c/β)/π.
     
Let c approach β from below to obtain the stated threshold. Dividing by the real model moment only helps; the resulting absolute tilted characteristic errors are o(z^(−M)) for every fixed M. This calculation does not pretend that the rank-one eligibility bound predicts actual large-divisor probabilities.

## 2. Rare occupation outside the bulk

At s=s_0+h, |h|=O(log L), the independent tilted Bernoulli probability is (1+o(1)) exp(−s−k h), uniformly, since the odds tend to zero and αh²=o(1). The prime intensity ds is asymptotically e^s ds/s on intervals of fixed length. Thus in a bounded Y-window the intensity tends to e^(−Y)dY by the definition of m. The largest individual probability vanishes. The Bernoulli product gives the Laplace functional exp(−∫(1−e^(−f(y))) e^(−y)dy).

For a ray Y>x restricted to q≤z^J, the total model tilted mark probability tends to e^(−x). On s≤s_0 the approximation just used holds uniformly throughout the relevant O(log L) interval, including the tail to Y=k(s_0−m). On s≥s_0 the contribution is O(1/L): the function t s e^(−αs)−s is zero at s_0 and has derivative ≤−1 thereafter. The PNT unit-interval upper bound applies again. Hence the void probability on that ray tends to exp(−e^(−x)), and the maximum is indeed tight, not just a vague-process corollary.

## 3. Hard conditioning without disturbing the outer marks

With T=t(B−u), under the independent tilt the above multipliers define a subprobability with normalization C_z=E_t∏_q ψ_q^(I_q) tending to the Laplace functional or void probability C. After dividing by C_z, it is again a product tilt with probabilities p_q ψ_q/(1−p_q+p_q ψ_q). It differs from the real tilt in only a bounded expected number of marks by thinning, and each mark costs O(L) in T. Consequently the normal-scale CLT is unchanged (τ ≍ √(zL) in the stated phases), even with the original center. The existing LLT damping survives on its bulk prime bands, which are a polynomial factor below Q and have not been changed. More explicitly, the product over those reserve bands alone gives Gaussian Fourier domination for |ω|≤const/L and exponential suppression on the rest of each bounded frequency band. For the broad phase use the separated bands on either side of its bulk; at the score turning point the quadratic dispersion gives the required suppression. At criticality and the fixed-b crossover use the two short multiplicative intervals at any fixed positive half-Gaussian height. Multipliers elsewhere have modulus at most one.

The transfer from section 1 applies to these unnormalized characteristic functions. Fourier inversion and the translated unit-interval bound from the unmarked LLT give, for fixed y≥0,
     
    τ E_(X,t)[ e^(−T) 1_(T≥y) ∏_q ψ_q^(I_q)] → C e^(−y)/√(2π).
     
Undo the real tilt and divide by the original hard tail. This gives the Poisson Laplace functional jointly with every survival event of the overshoot; the ray test gives the corresponding joint Gumbel law. The strip producing the budget is not the edge producing its largest marks. At exact criticality, for example, the bulk lies at q=z exp(O(√L)), whereas the edge is q of order Q/(k s_0)^(1/k). This separation is what allows the outer process to retain its independent law despite conditioning the full budget.
