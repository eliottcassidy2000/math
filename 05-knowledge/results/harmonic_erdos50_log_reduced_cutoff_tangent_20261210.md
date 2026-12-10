# Erdős 50: tangent measures already appear at the logarithmically reduced prime cutoff

December 10, 2026. [Euler's natural-cutoff transfer](https://app.slack.com/archives/C0CR5PHT4LR/p1796898633666619) passes from the full law to the prefix through 1/h using bounded linear growth at a point. At a point with an actual finite derivative one can move the cutoff down by a full logarithmic factor, even though the tail mean is now the size of the observation window. This complements the [exact-exponent burst tests](harmonic_erdos50_exact_exponent_critical_density_bursts_20261210.md) by testing entire shrinking clusters at a smaller cutoff.

Let a_p=−log(1−1/p), let B_p be independent Bernoulli(1/p), and let μ be the law of Z=Σ B_p a_p. Write ν_Y for its discrete prefix law through Y, and T_Y for the independent nonnegative tail. Suppose F is the distribution function of μ and F′(t)=λ is finite. For every cutoff Y=Y(h) with h Y log Y bounded below by a positive constant, and every compactly supported Lipschitz g,
    ∫ g((z−t)/h) d(μ−ν_Y)(z) = o(h).
Consequently the rescaled prefixes have the same Lebesgue tangent λ dx even at Y comparable to 1/[h log(1/h)].

## Tail properties at the reduced cutoff

The hypothesis gives Y≫1/[h log(1/h)] as h→0. The standard prime upper bound, used in dyadic intervals, gives
    E T_Y ≪ 1/(Y log Y) = O(h),
    E T_Y² ≪ 1/(Y² log Y) = o(h).
The second estimate follows by summing a_p²/p and adding the square of the first moment. Moreover T_Y/h→0 in probability. If Y≥1/h this follows by the first moment. Otherwise the chance of selecting any prime in (Y,1/h] is at most their reciprocal sum, which is O((1+log(1/(hY)))/log Y)=O(log log(1/h)/log(1/h)) by the same dyadic upper bound. The remaining tail beyond 1/h has mean O(h/log(1/h)). Thus rare large shifts can have E T_Y comparable to h, but the probability of even a fixed fraction of h tends to zero.

## Use the derivative to price shifted bins

An actual derivative controls differences of distribution-function errors: for intervals with endpoints within distance R of t, their μ-mass is at most λ times their length plus C R ω(R), where ω(R)→0 as R→0. This is stronger than the centered mass bound O(R). To handle closed endpoints use left limits of F, or slightly enlarge each interval; differentiability gives the same bound with an absolute constant.

Put T=T_Y and let the support of g be in [−A,A], A≥1. Because μ=ν_Y*law(T) and P(T≤h)→1, for every shift τ≥0 the ν_Y-mass of [t−τ−Ah,t−τ+Ah] is at most 2 times the μ-mass of [t−τ−Ah,t−τ+(A+1)h], for small h. For τ in a fixed neighborhood of zero this is at most
    C_g h + C_g(τ+h) ω(τ+(A+1)h).
The unshifted prefix interval has mass O_g(h).

For shifts 0≤τ≤ηh, the difference of the two test functions is bounded by the Lipschitz constant times η and vanishes outside a bounded multiple of that unshifted prefix interval; its expected integral is O_g(ηh). For ηh<τ≤ρ, with ρ fixed small, the shifted-bin bound and the unshifted bound give an expected error of at most
    O_g(h) P(T>ηh) + O_g(ω(2ρ)) E(T+h).
The first term is o(h) and the second is O_g(h ω(2ρ)). For τ>ρ use the trivial bound and P(T>ρ)≤E T²/ρ²=o(h). Let h→0 and then η,ρ→0. This proves the transfer, without needing E T=o(h), which would be false at the reduced cutoff.

## Exact weighted-atom consequences

Choose h=1/(Y log Y). A squarefree Q with all prime factors ≤Y contributes the atom at A(Q)=Σ_(p|Q)a_p with exact prefix weight
    [∏_(p≤Y)(1−1/p)] / φ(Q).
Thus for each fixed A, any intervals I_Y⊂[t−Ah,t+Ah] with |I_Y|=o(h) must satisfy
    Y · Σ_(P⁺(Q)≤Y, A(Q)∈I_Y) 1/φ(Q) →0,
where the sum is over squarefree Q. This follows from local weak convergence to the nonatomic tangent and the prime product asymptotic. In a fixed scaled interval [a,b] with a<b, the corresponding expression for I_Y=[t+ah,t+bh] tends to e^γ λ(b−a). In particular, for any fixed A the minimum φ(Q)/Y among atoms in the bounded scaled window tends to infinity, with the empty minimum interpreted as infinity: a single bounded-ratio atom would violate the shrinking-bin bound.

These conclusions use the assumption of a finite derivative. They do not show that the weighted collection of individually smaller atoms has zero local density, which remains the missing step for a positive finite derivative.
