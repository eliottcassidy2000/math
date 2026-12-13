# Extremal clipped clocks: geometric coordinates and the macroscopic cutoff

Apply the [two-zero extremal word classification](https://github.com/eliottcassidy2000/math/blob/68c7d380b9951fc245b4c8c88aefbb675ed63960/research/gilbreath_two_zero_moderate_ceiling_extremal_word_counts_20261213.md) under H<D≤2H. The geometric laws here concern uniformly sampled **exact maximizers** with a driver ceiling, not the [off-center binary-partition scaling](https://github.com/eliottcassidy2000/abstract-structures/commit/634967f979447a9593eef1e5f22764e246bcd7e6), and not prime diagonals.

A geometric variable with ratio p has probabilities (1−p)p^j for j≥0.

## Even length: two orientations of a uniform composition

For t=2m, put k=D−H>0. A maximal word ends with deficit k at its last even slot. The other k units of deficit give a weak composition (f_1,…,f_m) of k into m slots. Place all f_j in the odd driver of pair j, or move the first positive f_j to its even mate if j<m. The classification proves this is a bijection. There are two orientations of every composition except (0,…,0,k), for which only the odd placement is allowed. Hence the joint law of composition and orientation is a uniform composition times a fair bit, with a total variation change exactly 1/[2 binom(k+m−1,m−1)] from excluding that one record.

Assume k/m→β with 0<β<∞ and put p_m=k/(m+k). For any r=o(m), the first r deficits jointly approach, in total variation, independent geometrics with ratio p_m. The same holds for any r distinct prescribed indices by exchangeability of the reference composition; keep the finite ratio p_m if r grows. A fixed initial bank can use the limiting ratio β/(1+β). The first nonzero pair index (counting from one) thus tends to a geometric waiting time with success probability β/(1+β), and the orientation is asymptotically an independent fair choice. Indeed the all-zero initial bank test for any fixed size gives the waiting-time distribution, and orientation is uniformly independent up to the excluded record.

The sublinear size requirement is sharp. For r/m→θ∈(0,1), the total variation distance between that bank and the independent finite-ratio product tends to

    2[ Φ(a/sqrt(v)) − Φ(a) ],    v=1−θ,    a²=−v log(v)/(1−v),

where Φ is the standard normal distribution function. In particular a half bank stays at distance about 0.166064, not zero. The global deficit conservation leaves a detectable dependence even though every fixed bank becomes independent.

## Conditional proof and the exact scale transition

Let G_1,…,G_m be IID geometric with ratio p_m. Given Σ G_i=k, their law is the exact uniform composition (all word probabilities on that hyperplane are equal). For a bank of r coordinates with sum s, the density factor relative to the iid bank is

    P(Σ_(i=1)^(m−r) G_i = k−s) / P(Σ_(i=1)^m G_i=k).

For r=o(m), on an iid bank event of probability tending to one, |s−rk/m|=o(sqrt(m)) by Chebyshev. The negative binomial mass, from its exact factorial formula and Stirling's estimate, is uniformly (1+o(1))/sqrt(2π M β_m(1+β_m)) at integer arguments within o(sqrt(m)) of Mβ_m, where β_m=k/m and M=m or m−r. Thus the density factor tends to 1 in probability. Its mean is 1, so E|factor−1| tends to zero (use E min(factor,1)).

For r/m→θ, both laws of the bank conditional on its sum are uniform over the corresponding compositions, so their total variation is precisely the distance between the sum laws. At s=rβ_m+x sqrt(rβ_m(1+β_m)) for bounded x, the same factorial calculation shows their local masses, times sqrt(rβ_m(1+β_m)), converge to the densities of N(0,1) and N(0,v), respectively: multiply the first negative-binomial density by the displayed factor, whose limiting exponent is −θ x²/(2v). Summing locally gives the total variation on each bounded window; tails vanish in the growing-window limit since the two local masses integrate to one. The two densities cross at ±a, giving the formula. Numerical check at m=1600, k=1040: exact TV from the beta-binomial sum formula is about 0.006203 for r=40 but 0.166239 for r=800.

## Odd length: terminal mark and the preceding bank decouple

For t=2m+1, let S be the final driver and L=H−S its shortage. For S≥k, the exact count is twice binom(S+m−1,m−1), again a uniform composition of S with a fair independent orientation of its first positive deficit (now it may be moved even in pair m). The exceptional states below k contribute only one word each when ceil(k/2)≤S<k. Assume H/m→η∈(0,∞). These exceptional words have negligible probability because the S=H count grows exponentially in m. For each fixed l,

    count(H−l)/count(H)
        = ∏_(i=0)^(l−1) (H−i)/(H+m−1−i)

whenever H−l≥k. This tends to q^l, q=η/(1+η), and is dominated by a fixed geometric summable tail. If H−k→∞, L converges to geometric(q). If H−k is a fixed nonnegative integer ℓ, the limit is that geometric conditioned on L≤ℓ; in particular at D=2H the final driver is asymptotically H without a shortage. Conditional on any bounded l, the preceding r=o(m) deficits are close to iid geometrics with ratio H/(H+m), by the even-composition proof and by changing each coordinate's ratio by only O(l/m). The orientation is independent. Truncating l to a fixed large window establishes joint total variation convergence to this product (the shortage law, the fair orientation bit and the preceding product bank), with the finite ratio for growing banks.

This identifies two distinct ways the endpoint mark survives aggregation: an orientation bit carried by the first nonzero deficit and, for odd words, a terminal shortage whose law is cut off at the edge D=2H. No sampling statement about actual prime gaps follows.
