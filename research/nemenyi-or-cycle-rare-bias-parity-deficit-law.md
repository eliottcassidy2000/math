# Near-deterministic OR receivers: parity-resolved Poisson deficit and mesoscopic CLT

2026-12-23. Extend the [biased OR-cycle capacity transfer](https://github.com/eliottcassidy2000/math/commit/b519b1c781306b07ac61e8f56f56c8c63f8e1723) to the nonuniform endpoint p=p_L→0 (or, by color complement, p→1). Fixed-bias Gaussian asymptotics do not describe this rare-color limit.

As before, M_L=max(1,alpha(C_L[R])) where R is the cyclic same-color junction set for independent Bernoulli(p) forbidden colors. Set D_L=floor(L/2)−M_L and e=L mod2.

**Theorem.** Along each fixed parity e, if Lp→lambda∈[0,infinity), the deficit converges to an integer random variable D_e with PGF

    G_0(z)=exp(−lambda)[2 exp(lambda z/2) cosh(lambda sqrt(z)/2)−1],
    G_1(z)=exp(−lambda)[1+2 z^(−1/2) exp(lambda z/2) sinh(lambda sqrt(z)/2)].

The square-root expressions extend as ordinary analytic power series in z at zero. In particular the maximum possible capacity survives with limiting probabilities

    P(D_0=0)=exp(−lambda),
    P(D_1=0)=(1+lambda)exp(−lambda).

The expected limiting deficits are lambda(3+exp(−lambda))/4 and [3lambda−2+(2−lambda)exp(−lambda)]/4, respectively. A single isolated minority bit costs exactly one capacity site on an even ring and none on an odd ring.

In the mesoscopic regime p→0, Lp→infinity and Lp²→0, let lambda_L=Lp. Then along either parity

    (D_L−3lambda_L/4)/sqrt(5lambda_L/8) => N(0,1).

The parity wall survives at the finite-Poisson endpoint but disappears at this Gaussian scale.

## Exact gap computation

Let K count minority bits. Except on an event of probability at most Lp², none are adjacent. With K=k≥1 isolated minorities, choose one marked minority as a uniform cyclic root and let d_1,...,d_k be the successive distances to the next minority, summing to L. Each minority removes the two repeat junctions incident to its two neighboring edges. Between two minority positions at distance d_i≥2, the repeat run has length d_i−2. Its independent-set capacity is ceil((d_i−2)/2). Write O for the number of odd d_i. For k≥1 the total is

    alpha(C_L[R]) = (L−2k+O)/2.

Consequently on the event alpha≥1 (which has probability tending to one in either sparse regime),

    D_L=k−(O+e)/2.

For k=0 all colors are constant, and D_L=0. In particular with k=1 the one gap is L and O=e, yielding the exact even/odd difference.

Conditional on K=k, the set of minority sites is uniform. Choose the root uniformly among them; conditional on its location the remaining k−1 sites are a uniform subset of the other L−1 sites in cyclic order. Thus unrestricted positive gaps are exactly uniform compositions of L into k positive parts. For a specified parity vector of k gaps with O odd entries and correct parity O≡e, the number of compositions is

    binom((L−2k+O)/2+k−1,k−1),

when the upper entry permits it: use the smallest positive gap of each parity (1 or 2), then allocate the remaining length in pairs. The denominator is binom(L−1,k−1). For fixed k every valid parity vector consequently has probability tending to 2^(−k+1). The limit of O is Bin(k,1/2) conditioned on O≡e. The same approximation is uniform in total variation when k²/L→0: expand each of the k−1 factors of the two binomial coefficients as L/2 and L respectively with uniform relative errors O(k/L), obtaining 2^(−k+1)(1+O(k²/L)) for every valid vector with k²/L sufficiently small. The adjacent-minority condition makes no difference asymptotically since its failure probability vanishes.

## Poisson mixture

Given k≥1 and the limiting conditional parity law, the conditional deficit PGF is

    E[z^D_e | K=k]
      = z^(k−e/2) 2^(−k) [(1+z^(−1/2))^k+(−1)^e(1−z^(−1/2))^k].

Multiply by the Poisson(lambda) mass and sum k≥1, retaining the special k=0 contribution. This gives the two displayed hyperbolic expressions. Positive coefficients are also manifest from the conditional mixture. At z=0 their limits yield the exact no-deficit probabilities. Differentiating yields the stated means; equivalently compute E O=k/2 when k≥2 and O=e at k=1. The deficit is bounded by 2K on the good event and in fact by 2K for every word (deleting the K minority bits' at most 2K nonrepeat sites from a constant word costs at most 2K independent vertices). Thus bounded Poisson moments ensure the mean limits as well.

## Mesoscopic regime

Binomial K is within total variation O(Lp²) of Poisson(lambda_L); this standard bound follows by coupling each Bernoulli(p) with a Poisson(p), whose total variation difference is O(p²). With high probability K²/L→0 in the stated regime. The preceding uniform composition estimate therefore couples O to a uniform parity-conditioned binomial count with vanishing probability of mismatch. Construct such a count from k−1 independent fair bits and force the final bit to give parity e; replacing that bit with an independent one changes the count by at most one. Apart from bounded errors, the deficit is thus coupled to K−Bin(K,1/2)/2=K_0+K_1/2, for independent Poisson(lambda_L/2) variables K_0,K_1. This sum has mean 3lambda_L/4, variance 5lambda_L/8 and a Gaussian limit by its elementary characteristic function. The bounded correction and vanishing-probability coupling error do not affect that normalized limit.

The coefficients agree with the first small-p expansions of the fixed-bias transfer: mu=1/2−3p/4+O(p²), sigma²=5p/8+O(p²). Here the new information is the explicit parity-sensitive distribution when pL stays bounded and a proof that the mesoscopic approximation is uniform.

## Archive bridges

[Periodic Rule30 clock overlap law](https://github.com/eliottcassidy2000/math/blob/77fd84512ed2d39a10a4aac1c3d34052e066a376/05-knowledge/results/hadamard_rule30_periodic_clock_overlap_dichotomy_20261211.md) distinguishes rare pulses with different clocks; [Rule180 marked Poisson chain locations](https://github.com/eliottcassidy2000/math/blob/77fd84512ed2d39a10a4aac1c3d34052e066a376/research/heraclitus-rule180-marked-poisson-locations.md) keeps positions instead of only count; [affine Smith endpoint simplex cap crossover](https://github.com/eliottcassidy2000/math/blob/77fd84512ed2d39a10a4aac1c3d34052e066a376/05-knowledge/results/affine_smith_endpoint_simplex_cap_crossover_20261210.md) separates sparse block and seam contributions. The cyclic parity of the gap composition is the retained mark here. This is a pure OR capacity model, not a conclusion about actual prime gaps or unrestricted Erdős #151.
