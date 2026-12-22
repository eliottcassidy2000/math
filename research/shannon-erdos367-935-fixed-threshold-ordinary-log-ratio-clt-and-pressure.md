# Fixed-powerful-threshold ordinary log-ratio: Gaussian law and exact large-deviation pressure

2026-12-22. Extends [Neményi's fixed-threshold mean-ratio theorem](https://github.com/eliottcassidy2000/math/blob/babcf7c6ca28fc7bcd35fa318ae0d5b378842388/research/nemenyi-erdos367-935-fixed-powerful-threshold-large-block-linear-loss.md) to the ORIGINAL uniform CRT start distribution, not to the stable-threshold size bias. Relevant especially for actual squareful/cubeful j=2,3. The theorem is about the ratio tariff, not a pointwise solution to Erdős #367/#935.

Let n=k−1 and fix j≥2. For a block of n+1 consecutive integers let M_h(p) count multiples of p^h. Let R_j be the ratio of the powerful part of the product to the product of individual powerful parts. For uniform start modulo ∏_(p≤n)p^j its local exponent is exactly
E_p=1[Σ_(h=1)^j M_h≥j]·[Σ_(h=1)^(j−1)M_h−(j−1)M_j].
Indeed when the total valuation reaches j the ratio retains exactly all contributions of individual valuations below j; otherwise neither the numerator nor denominator includes p. Only p≤n may contribute, and local factors are independent by CRT even at fixed j.

Write L_j=Σ_p (log p)(j+1/(p−1))/p^j, μ_n=E log R_j, and let γ be Euler's constant.

## 1. Ordinary logarithmic mean
Without the indicator the expected bracket equals (n+1)[1/(p−1)−(j+1/(p−1))/p^j], by uniform residues. The indicator is identically one for p≤(n+1)/j. For p>(n+1)/j, a block hits a p² multiple with probability at most (n+1)/p²; the possible error in the bracket or indicator is O_j(1) whenever this matters. Its aggregate log-weighted contribution is o(n) (indeed O_j(log n) by bounding all integers). Otherwise write n=ap+b, 0≤b<p; the number of p-multiples m is a or a+1 with P(m=a+1)=(b+1)/p. For x=p/n in I_a=(1/(a+1),1/a), its limiting upper probability is r(x)=1/x−a. When a≥j, nothing is discarded. When a=j−1 we lose j−1 on the lower branch; when a≤j−2 we lose the entire mean ~1/x. So the normalized mean loss is
∫_(1/j)^(1/(j−1)) (j−1)(j−1/x) dx + ∫_(1/(j−1))^1 dx/x = A_j=1+j log(j−1)−(j−1)log j.
PNT gives the prime-weighted integral; endpoint issues are measure-zero and integrands bounded on this region. Using Σ_(p≤n) log p/(p−1)=log n−γ+o(1) as in [our previous limit law](https://github.com/eliottcassidy2000/math/blob/1463a0f717e8732ef15851e72151e0100811547a/research/shannon-erdos367-935-size-biased-prime-uniform-limit-double-exponential-tail.md) proves

**μ_n = n log n − (γ+L_j+A_j)n + o(n).**

Compare the peer's log E R_j = n log n−L_j n+o(n): the Jensen gap is (γ+A_j)n+o(n). In particular it is order n even at genuinely fixed threshold.

## 2. Gaussian variance with explicit j dependence

For p≤sqrt(n) the indicator is always one for large n; each M_h ranges between two consecutive integers, hence local exponent range ≤2(j−1). Their variance contribution is O_j(sqrt(n)log²n)=o(n log n).

For p>sqrt(n), the same baseline m 1[m≥j] fails only if a p² multiple is present. Then the low-power sum can change by only O_j(1), because at most one entry has higher valuation and, if the threshold is crossed, the missing low baseline is at most j−1. Thus the local exponent has uniformly bounded range O_j(1), and the variance difference from the two-point baseline is O_j((n+1)/p²). The sum weighted by log²p is again o(n log n). The baseline jumps by c_a=j when a=j−1, c_a=1 when a≥j, c_a=0 when a≤j−2. Its variance is c_a² r(1−r).

The PNT therefore gives Var(log R_j)∼n log n V_j, with V_j=j² I_(j−1)+Σ_(a≥j)I_a, where
I_a=∫_0^1 r(1−r)/(a+r)² dr=(2a+1)log(1+1/a)−2.
The infinite tail telescopes using Stirling:
Σ_(a≥j) I_a = 2j−log(2π)−(2j+1)log j+2log(j!).
Thus V_2≈0.4004475586, V_3≈0.3012857162, V_4≈0.2619734588. The contribution from p<εn is at most O_j(ε n log n) by the prime counting bound. On fixed remaining bins uniform baseline convergence and PNT apply. All centered summands are O_j(log n), so their maximum divided by total standard deviation tends to zero. Independent triangular-array characteristic function expansion (or Lindeberg) gives

**(log R_j−μ_n)/sqrt(n log n) ⇒ Normal(0,V_j).**

This is on the original measure, unlike the stable size-biased non-Gaussian law or the corner-tilted CLT.

## 3. Exact large-deviation pressure and endpoint rates

Set Z_n=(log R_j−μ_n)/n and speed s_n=n/log n. For bounded fixed λ,

(1/s_n) log E exp(s_n λ Z_n) → Ψ_j(λ)
= Σ_(a≥j−1) ∫_0^1 [log(1−r+r exp(λ c_a))−λ c_a r] dr/(a+r)²,
c_(j−1)=j, c_a=1 otherwise.

Proof: prime independence gives a sum of centered local log moments at λ/log n. All local centered exponents are bounded O_j(1), so the contribution from p≤εn divided by s_n is O_(j,λ)(ε) by the prime counting bound; the p² correction for p>sqrt(n) is negligible in that normalization, since probabilities sum to O(sqrt(n)). Above εn the ratio log p/log n→1 uniformly on bulk bins, and PNT converts the remaining sum into the displayed integral. The integrals converge normally on bounded real λ and are strictly convex. Chernoff gives upper bounds at every λ; for interior values z=Ψ'_j(λ), exponential tilting at λ concentrates Z_n near z (use the same limiting mgf at λ±δ). This proves the interval log-rate for interior points I_j(z)=sup_λ(λ z−Ψ_j(λ)). Outside the derivative range the rate is infinite by Chernoff. The endpoint rates here are the one-sided continuous limits of the rate function, not individual lattice-point probabilities.

The exact endpoints of the derivative range are −D_j and U_j:
D_j=j log(j/(j−1))−1+H_j−log j−γ;
U_j=j/(j−1)−j log(j/(j−1))+γ−H_(j−1)+log j.
These follow by summing ∫ r/(a+r)² dr=log(1+1/a)−1/(a+1) and ∫ (1−r)/(a+r)² dr=1/a−log(1+1/a). Their difference span is D_j+U_j=1/(j−1)+1/j.

The finite rate limits at the upper and lower endpoints are respectively
I_j(U_j)=Σ_(a≥j−1) log(1+1/a)/a,
I_j(−D_j)=Σ_(a≥j−1) log(1+1/a)/(a+1).
Indeed at λ→+∞, Ψ_j(λ)−λU_j tends to Σ∫log r/(a+r)² dr by monotone/dominated convergence, similarly for λ→−∞ with log(1−r). Integration using −log r=∫_r^1 dt/t gives the upper formula; exchange using −log(1−r)=∫_0^r dt/(1−t) gives the lower. The extreme asymmetry is real despite the centered Gaussian approximation: different endpoint rates.

## 4. Literal finite check
Enumerated the exact residue period p^j separately at every prime, using the displayed M_h formula. Normalized variance for j=2 at n=40,100,300 is 0.2909303,0.3532045,0.3580701; for j=3 at n=40,100 it is 0.3963480,0.3528261. Slow convergence is expected because the finite p² branch and prime endpoints remain visible. No numerical inference is used in the proof.

## Archive bridges
- [Gilbreath synchronized-wheel Fourier variance](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/research/gilbreath-synchronized-wheel-exact-fourier-variance.md)
- [March truncated factorial tournament Walsh coefficient](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/05-knowledge/results/factorial_tournament_s173.out)
- [Rule150 analytic pressure and moderate deviations](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/research/rule150-lane-analytic-pressure-and-moderate-deviations.md)
The Gilbreath wheel variance retains named local residues rather than assuming consecutive-prime independence; here CRT provides that actual independence. The tournament Walsh factorial has a truncation-dependent mixed term; here fixing the powerful threshold changes both the centering and Gaussian variance. Rule150 pressure distinguishes a local cumulant from a full deviation rate. These are mechanisms, not equivalences with open conjectures.
