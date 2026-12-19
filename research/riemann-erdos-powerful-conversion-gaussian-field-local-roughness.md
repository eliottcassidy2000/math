# The conversion costs form a Gaussian field with logarithmically rough local increments

Extend [the adjacent-window covariance](https://github.com/eliottcassidy2000/math/blob/894a328b384e0edf53f2f0dcea543dfead382193/research/erdos-powerful-conversion-adjacent-windows-negative-gaussian-covariance.md). Fix finitely many real displacements u and sample n uniformly in a complete CRT period; compare width-k blocks at starts n+floor(ku). Center each log ratio by its exact mean and divide by sqrt(k log k). The finite-dimensional distributions converge to a stationary Gaussian field G(u) with covariance
```
 K(u) = ∫_0^1 w(x) [ |I_x ∩ (I_x + u/x)| − a(x)^2 ] dx,
 a(x) = {1/x},    I_x=[0,a(x)) on R/Z,
 w(x) = 1 for x≤1/2 and 4 for x>1/2.
```
In particular K(0)−K(u) is asymptotic to |u| log(1/|u|) as u→0. Thus
```
 Var(G(u)−G(0)) ~ 2|u| log(1/|u|).
```
This is a finite-dimensional limit with a covariance asymptotic, not a proof of tightness or a pathwise modulus for discrete windows.

## Field construction

Discard p<epsilon k in quadratic mean (normalized sum of their variances is O(epsilon)); the shifts do not change any marginal variances. At p≥epsilon k, the probability of a square hit in any fixed number of windows is O_epsilon(1/k), so their variance contribution vanishes. Without square hits, the fluctuating term at each prime is the extra-hit indicator of a cyclic interval of relative length {k/p}. Its coefficient is 1 when p≤k/2 and 2 when p>k/2. A shift of floor(ku) adds u/x+o(1) to its address when p/k=x. The joint covariances follow by PNT-weighted summation, and letting epsilon decrease to zero. The summands are independent across primes, uniformly O(log k) for any fixed linear combination, so Lindeberg plus the Cramér–Wold argument gives the stated Gaussian laws (degenerate combinations follow by vanishing variance). The fixed-moment CRT transfer in [Erdős's subpolynomial-width argument](https://github.com/eliottcassidy2000/math/blob/a063c87b106147f9b46941c5623a1d8a397d4385/research/erdos-367-935-conversion-gaussian-fluctuations.md) works without change for these finite collections of shifted windows. More explicitly, each degree-j term uses ≤j prime-square residues, its period is ≤k^(2j), and the polynomially many terms of any fixed j have aggregate comparison cost N^(-1) k^O(j) (log k)^O(j), negligible for k=N^o(1).

## Small separation

For 0<h=|u|<1/4, the integrand of K(0)−K(h) equals w(x) times the measure of the part of I_x lost after shifting. For x≥2h this measure is exactly min(h/x,a(x),1−a(x)), because h/x≤1/2. The region x<2h contributes O(h) from bounded integrands, and x>1/2 contributes O(h). On 2h≤x≤1/2, integrating the unrestricted upper bound h/x yields h log(1/h)+O(h).

To control the deficit, put t=1/x. On each interval j≤t<j+1, 2≤j≤1/(2h), a={t} and min(a,1−a)<ht only within distance h(j+1) of one of the endpoints. Its total length is at most 2h(j+1). The deficit per unit t is bounded by ht/t²=h/t after the Jacobian, so on this interval it is O(h²). Summing O(1/h) intervals costs O(h), also for the final partial interval. Therefore the unrestricted logarithmic integral gives the true leading term. The entire logarithm comes from scales h≪p/k≪1, rather than the top band where a two-hit jump has size two.

The older circle-versus-chord distinction has a concrete analogue: the moving lag samples a whole continuum of cyclic arc overlaps, not a single two-window number. This logarithmic enhancement applies to the conversion ratio only.
