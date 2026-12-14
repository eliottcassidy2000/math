# The Frobenius subset ratio at every macroscopic density, with prefactor

In the [even-square projective census](https://github.com/eliottcassidy2000/math/blob/2b15158792bfcac6b946a70b7cf25defecac0205/research/projective_subset_frobenius_even_square_fields_coset_closed_census_20261214.md), write F_s/N_s for the fraction of projective classes of s-point subsets fixed by quadratic Frobenius. This refines the entropy rate and extends the [middle-size prefactor](https://github.com/eliottcassidy2000/abstract-structures/blob/7980acf5cab67dabe70968a8ed6dec8b620a9d4b/cards/marked-ray-escape/frobenius-orbit-asymptotics.md) uniformly to every density in a fixed compact subinterval of (0,1).

Put n=q²+1, f=q+1, α=s/n, t=√(α/(1−α)), b=t/(1+t), and g=log(1+t)−(1/2)log(1+t²). Then

    F_s/N_s  ~  q(q²+1)/√2 · exp[−(n/2)H(α) + f g − (b−α)^2/(4α(1−α))].

Use α=s/n itself, not merely its limit in the exponent. At α→1/2 along the middle size, this reduces to q(q²+1)/√2 times 2^(−(q²−q)/2). Off center there is an order-q correction and a nontrivial order-one shift, determined by the singleton tilt.

## Only the two neutral classes matter at leading order

The ordinary average is dominated by identity, contributing binom(n,s)/|PGL₂(F_(q²))|. Any other ordinary permutation has at most two singletons and all other cycles length at least two, so its fixed coefficient is at most exp((n/2)H(α)+O(1)). The twisted average is dominated by pure Frobenius, contributing [z^s](1+z)^f(1+z²)^M / |PGL₂(F_q)| with M=(n−f)/2. Every other twisted type has at most two 1- or 2-cycles and all remaining cycles length ≥3. Its coefficient is at most exp((n/3)H(α)+O(1)). The estimates use z=(α/(1−α))^(1/2) or the corresponding cube root and 1+z^ℓ ≤ (1+z^d)^(ℓ/d) for ℓ≥d, respectively. Thus polynomial group orders do not compete with these exponential gaps.

## Tilted coefficient, including its parity

Let u=log z and find the positive saddle u* with logarithmic derivative s. At this saddle the coefficient divided by exp(Ψ(u*)) is the probability that X+2Y=s, where X and Y are independent binomials with sizes f and M and parameters exp(u*)/(1+exp(u*)) and exp(2u*)/(1+exp(2u*)). Here Ψ(u)=f log(1+exp u)+M log(1+exp 2u)−su.

The mean of X fluctuates on the q^(1/2) scale, smaller than Y's scale q. With exponentially small error in a positive power of q, X differs from its mean by at most q^(3/4). By parity, only X congruent to s modulo two counts, and this parity has probability 1/2+o(1) uniformly (use the binomial parity formula). Given such X in the window, Y is required at distance o(q) from its mean, since the saddle sets the total mean to s. Stirling gives a uniform probability (1+o(1))/√(2π M α(1−α)) there. Therefore the coefficient prefactor is (1+o(1))/√(4π n α(1−α)). Compared with ordinary binom(n,s) this gives the factor 1/√2.

Finally put u₀=log t. Write Ψ(u) as (n/2)log(1+exp(2u))−su plus f(log(1+exp u)−(1/2)log(1+exp(2u))). The first part has minimum at u₀, with curvature 2nα(1−α). The second has derivative f(b−α) there. Thus u*−u₀=−f(b−α)/(2nα(1−α))+O(1/n), and substitution gives Ψ(u*)=nH(α)/2+fg−f²(b−α)^2/(4nα(1−α))+o(1). Now f²/n→1 and the group-order ratio is exactly q(q²+1), yielding the formula.
