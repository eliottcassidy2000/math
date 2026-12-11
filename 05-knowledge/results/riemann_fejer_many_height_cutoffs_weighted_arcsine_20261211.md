# Many-height Fejér cutoffs have an exact exponential normalization

The [alternating microscopic-height hierarchy](https://github.com/eliottcassidy2000/math/blob/eccb74b5daad55879769b91f7738f94b691d28ee/05-knowledge/results/grh_fejer_binomial_microheight_log_hierarchy_20261211.md) expresses the cutoff of an (m+1)-height bank through the minimum ρ_m of E|P(R)| for monic parity-m polynomials and R distributed as Gamma(2,1). Here the large-m constants have a closed leading asymptotic:

    log ρ_m = m log m + m log(π/(4e)) + o(m),
    A_*(m)^(1/(2m)) ∼ 8e/(π² m).

The original theorem takes the height u to infinity with m fixed. This note takes m→∞ in the resulting sequence of constants; it does not assert a joint large-u, large-m approximation or a claim about GRH.

## Put the polynomial on a symmetric line

For a parity-m polynomial the Gamma norm equals the integral on R with density |x|e^(−|x|)/2. Any monic polynomial can be projected to its parity part by averaging P(x) with (−1)^m P(−x); the symmetric integral cannot increase. So there is no loss in using parity-m polynomials. Write P(mt)=m^m q(t), with q monic. Its norm is m^(m+2) times

    J_m(q) = integral_R |q(t)| (|t|/2) e^(−m|t|) dt.

We show the minimal J_m has m-th root tending to exp(γ), with γ=log(π/4)−1, by an elementary potential calculation.

## Lower bound from one dual arcsine measure

Write a=π/2 and let μ_a have arcsine density η_a(t)=1/[π sqrt(a²−t²)] on [−a,a]. The logarithmic potential of the arcsine law of radius s is

    U_s(t) = log(s/2)                                 for |t|≤s,
    U_s(t) = log((|t|+sqrt(t²−s²))/2)                  for |t|>s.

This is the circle logarithmic mean after t=s cos θ, or follows by differentiating the exterior integral and matching at s. For every complex root z, the corresponding log integral is at least log(a/2) (compare first with its real part). Also E_(μ_a)|t|=2a/π=1. Restrict J_m to that interval and apply Jensen to the ratio of the integrand to η_a. It gives

    log J_m(q) ≥ m[log(a/2)−1] + integral log[|t|/(2η_a(t))] dμ_a(t).

The last integral is a finite constant independent of m. This lower bound holds for every monic polynomial, not only the minimizers.

## Upper bound from a whole interval of arcsine measures

Let ν be the uniform mixture of the radius-s arcsine laws over 0<s<a. Its potential at zero is

    U_ν(0) = (1/a) integral_0^a log(s/2) ds = log(a/2)−1.

For 0<t<a, only radii s<t contribute to the derivative of the potential and

    U_ν'(t) = (1/a) integral_0^t ds/sqrt(t²−s²) = π/(2a)=1.

For t>a the same integral stops at a and its derivative is at most 1. By symmetry U_ν(t)−|t|≤γ everywhere, with equality on [−a,a].

Choose the m midpoint quantiles of ν as the roots of q_m. The empirical measures converge weakly to ν and the roots are paired about zero (with a central zero for odd m), so these trial polynomials already have the requested parity. On any compact interval,

    limsup_(m→∞) sup_t [m^(−1) log|q_m(t)|−|t|] ≤ γ.

For completeness take a maximizing subsequence t_m→t. Replace the log kernel by max(log|t_m−x|,−L), a continuous bounded function on the compact domain, to bound the limsup by its ν integral. Let L→∞ to recover U_ν(t). Outside a sufficiently large fixed radius, |q_m(t)|≤(|t|+a)^m and log(|t|+a)−|t| has derivative ≤−1/2 on the positive tail. The two tails thus contribute at most exp(mγ+o(m)) as well. These trial polynomials prove the matching upper bound for J_m.

Multiplying back by m^(m+2) gives the stated norm asymptotic, and A_*=[(π/2)^m ρ_m]^(−2) then gives the cutoff constant. The geometric dictionary here is exact: a single arcsine law certifies the lower bound, while averaging its radii gives a root distribution that attains the same exponential price.
