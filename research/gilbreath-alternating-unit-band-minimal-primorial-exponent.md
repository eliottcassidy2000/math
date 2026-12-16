# The alternating unit-band has sharp primorial exponent one

The [exact alternating half-gap wheel test](https://github.com/eliottcassidy2000/math/blob/06424be0aab4801769995ef654e8559882c96749/research/gilbreath-alternating-unit-band-sharp-primorial-and-dickson.md) gives a lower primorial through m and an upper primorial through 2m for a 2m-entry band. The gap between those two exponential scales can be closed. This is an unconditional **admissibility** result, not a claim that such bands are actual prime runs without Dickson's conjecture.

**Theorem.** Let g_min(m) be the least positive g for which the offset word with half-gaps g,g+1,g,g+1,…, of length 2m in entries, misses a residue at every prime. Then

    log g_min(m) = (1+o(1))m.

More precisely, put Q=product of the odd primes ≤m and P=product of primes m<p≤2m. For each fixed ε>0 and all sufficiently large m there is an admissible choice

    2g+1 = Q(2u+1),             0≤u<P^ε.

In particular the extra multiplier above the forced primorial is subexponential in m. This uses [Weil's bound for additive rational-function sums](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) and repeated elementary Cauchy–Schwarz differencing over the small prime factors of P.

## 1. The local mask and its short-shift correlations

Use s=2g+1=Q(2u+1). For m<p≤2m and s≠0 let h=(1−s^(-1))/2 in F_p. The two progressions cover the wheel exactly when p−m≤h≤m, with h represented in [0,p−1]. Define f_p(u) to be 1 if p passes, otherwise 0. Its value at s=0 is 1. Away from that pole it is the indicator of the union of the two intervals outside [p−m,m], evaluated at h. The missing h=1/2, whose representative is (p+1)/2, lies inside the excluded interval. Consequently the local mean is

    ρ_p = 2(p−m)/p.

Write g_p=f_p−ρ_p. After writing the interval indicator as a finite additive Fourier expansion, off the pole g_p(u) is a constant −1/p plus a combination of exp(2πi c/(p s)) for c≠0. (The constant and h's affine transform are accounted for in the coefficients.) The sum of absolute values of the nonconstant coefficients is O(log p), by the geometric-sum bound for an interval.

If d fixed shifts ξ_i have distinct residues mod p, then

    |sum_(u mod p) product_(i≤d) g_p(u+ξ_i)| ≪_d sqrt(p)(log p)^d.

Indeed discard the at most d pole positions, which cost O(d). Expand the Fourier expressions. The all-constant term contributes at most p^(1−d). Every other term has a nonzero simple pole at some distinct shifted site. Such a rational function is not of the form H^p−H+constant (a pole of H^p−H has order divisible by p). Its additive complete sum is O_d(sqrt(p)) by Weil. Restoring the designated exclusions in those sums costs only O(d) per term. At a prime where shifts collide, the absolute trivial bound is p. All constants are independent of Q and of the shifts.

The full density ρ=product ρ_p satisfies ρ=P^(-o(1)). Primes within m/(log m)^2 of m contribute O(m/log m) to −log ρ even by the number of integers there. Every other local density is ≫1/(log m)^2, and there are O(m/log m) such primes. The prime number theorem gives log Q~m and log P~m.

## 2. Uniform cancellation on any nonempty set of centered local masks

Let H=floor(P^ε) and assume 0<ε<1. We prove, uniformly for nonempty sets of middle primes S,

    |sum_(0≤u<H) product_(p∈S) g_p(u)| ≤ H P^(−c_ε)

for all sufficiently large m, allowing a smaller positive c_ε than throughout the proof. Put P_S=product_(p∈S) p. If P_S≤P^(ε/3), the complete mean is zero by CRT and at most one period remains, giving the claim directly.

Otherwise partition P_S=A_1···A_r B into coprime products of its prime factors so that

    P^(ε/4) ≤ B ≤ P^(ε/3),       A_i ≤ P^(ε/3),       r = O_ε(1).

For example reserve B first by multiplying primes until crossing P^(ε/4), then make the other chunks the same way except the last one. Each prime is at most 2m=P^o(1), so crossing stays below P^(ε/3). Take U=floor(P^(ε/3)). Each shifted interval spans O(H), since U A_i≤P^(2ε/3).

**One Cauchy–Schwarz step.** If F is A-periodic with |F|≤1 and G is bounded, shift the finite sum S_I=sum_(u∈I) F(u)G(u) by u↦u+hA, average 1≤h≤U, and apply Cauchy–Schwarz on the union of those translated intervals. The nonnegative square lets one discard the bound |F|²≤1 before expanding. Changing variables in each off-diagonal term gives

    (|S_I|/H)^2 ≪ U^(-1) + (1/U) sum_(1≤h<U)
               |sum_(u∈I∩(I−hA)) G(u+hA) overline{G(u)}|/H.

The diagonal contributes at most U H before normalization. The same bound holds whenever |I|≤H. Apply this for A_1, then A_2 inside every resulting correlation, and so forth, using Cauchy–Schwarz for the averaging over previously chosen h values. At each step the products of shifted local functions in the factor being removed are still periodic with its A_i and bounded by 1. The final sums are over some interval of length at most H, and their B-local shifts are all subset sums ξ_J=Σ_(i∈J) A_i h_i (at most 2^r shifts). Thus it suffices that the mean absolute final sum, divided by H, is P^(−c) for some c>0. Iterating the displayed inequality and taking square roots then gives the claim, with an exponent depending only on ε.

**Bad prime control.** Let R_0 be a fixed bound for r and choose η=ε/(100·3^R_0). Any difference of two formal shifts is a linear form Δ=Σ ε_i A_i h_i with ε_i∈{0,±1}, not all zero. Its nonzero coefficient is a unit modulo B. For squarefree d|B, fixing the other h_i gives at most a fraction 1/d+O(1/U) of choices satisfying d|Δ. If gcd(Δ,B)>P^η, some subproduct divisor d of it lies between P^η and (2m)P^η, since its prime factors are at most 2m. There are at most 2^ω(P)=P^o(1) choices. A union bound shows that the fraction of shift tuples with any such large gcd is P^(−η+o(1)). This reasoning also excludes integer coincidences of the shifts on the good tuples.

On any remaining tuple, let B_bad be the product of primes in B at which two shifts coincide. There are fewer than 3^r nontrivial difference forms, so B_bad≤P^(η3^r)≤P^(ε/100). CRT and the local bound of Section 1 give for the absolute complete B-sum

    ≪ B^(1/2) B_bad^(1/2) P^o(1).

The factors implicit in the local bounds contribute P^o(1) because d is bounded in terms of ε and every prime is between m and 2m. Divide the interval of the final sum into complete periods and one remainder. The resulting average divided by H is bounded by

    (B_bad/B)^(1/2) P^o(1) + B/H,

an exponentially small power of P since B≥P^(ε/4) and B≤P^(ε/3). On bad tuples the normalized sum is at most 1. This proves the claimed uniform cancellation.

## 3. Assemble the masks and apply the actual scope

Expand product f_p as product (ρ_p+g_p). Its constant term gives Hρ; the other 2^ω(P)−1 terms in the expansion, each weighted by a product of means at most 1, give total O(H P^(−c_ε+o(1))). Since ρ=P^(-o(1)), the count is positive. The lower primorial requirement Q|2g+1 implies log g_min≥(1−o(1))m, and our positive count makes log g_min≤(1+ε+o(1))m for every fixed ε>0.

The grouped CRT prefixes are not independent random samples; the small-prime shift calculation is what provides the joint estimate. As in the [original conditional consecutive-prime lift](https://github.com/eliottcassidy2000/math/blob/06424be0aab4801769995ef654e8559882c96749/research/gilbreath-alternating-unit-band-sharp-primorial-and-dickson.md), Dickson plus a separate CRT prescription for omitted points would make each chosen finite word occur among consecutive primes. The theorem here makes no such unconditional claim and does not decide the first-column Gilbreath sign.

## Quantitative version: uniform short intervals and the exact product density

The preceding argument is uniform in the position of the interval and gives a slowly shrinking ε. For definiteness put ε=1000/log log m once that is less than 1. It works on **every interval of integer multipliers of length H≥P^ε**. It also works unchanged if 2u+1 is replaced by an affine function a u+b with gcd(a,P)=1 (choose a even and b odd if an odd multiplier is required). For sufficiently large m the accepted fraction on each such interval is

    ρ + O(exp(−c m/(log m)^(1/20)))

with an absolute c>0. In particular an admissible odd multiplier exists below exp(O(m/log log m)), not just below exp(o(m)) without a rate.

To track the constants, take R_0=ceil(5/ε)+3 and η=ε/(100·3^R_0). The greedy prime-factor split still has r≤R_0. On good shift tuples d≤2^R_0; Weil's constant for distinct shifts is O(d), since the rational function has at most d simple poles. The local factor beyond sqrt(p) in the complete B-sum therefore costs at most exp(O(ω(P) d log log m)). Here 6^R_0≤(log m)^(1/100) for large m, so the local-factor loss is exp(O(m/(log m)^(0.98))). The counting of divisors in the bad-tuple bound costs exp(O(m/log m)), which is negligible compared with P^η. Thus the final normalized mean is O(P^(−η/2)), with a smaller constant in this exponent harmless. The differencing inequality has an absolute multiplicative constant at each step; taking the successive square roots gives total bounded prefactor and power at least η/(C·2^R_0). The expansion into centered masks costs 2^ω(P), negligible against this power saving. Terms with P_S≤P^(ε/3) still contribute at most one incomplete period. No proof parameter depends on the interval's start. An invertible affine change preserves the local mean, simple poles, and the condition for pole collisions.

Finally,

    log ρ = −(log 2 + o(1)) m/log m.

Indeed the sum of log ρ_p equals the sum over the middle primes of f(p/m), with f(x)=log(2(x−1)/x). Ignore p−m≤m/(log m)^3 at cost O(m/log²m), by bounding the number of integers and the largest absolute logarithm. On the remaining interval the classical prime number theorem with error O(m exp(−c' sqrt(log m))) and partial summation apply, since f has variation O(log log m) there. The limiting integral is ∫_1^2 f(x) dx = −log 2. The short-interval error above is negligible even relative to this explicitly evaluated density.

## Arbitrary amplitude and parity: the forced divisor is still the right scale

Use the [exact amplitude/odd-length wheel census](https://github.com/eliottcassidy2000/each-problem/blob/8b9840095b2f6c1552961e81032941396bce0e7c/gilbreath/alternating-amplitude-prime-divisors-and-odd-length-phases.md) for 2m+e entries, e=0 or 1, with half-gaps g,g+d. The correct variable is s=2g+d. Let Q_d be the product of the odd primes that are either ≤m+e or divide d and are ≤2m+e. Each such prime forces s=0; there is no requirement on higher divisors of d beyond the finite wheel. Let P_d be the product of all other odd primes through 2m+e. Then uniformly in every integer d≥1 there is a positive admissible g with

    s ≥ max(d+2,Q_d),       s ≤ d + Q_d exp(O(m/log log m)).

For any d, any first gap must satisfy the displayed lower inequality. Thus the least admissible s obeys log s_min = max(log d,log Q_d)+O(m/log log m). In particular the leading exponent adds the logarithms of exactly those middle primes that the amplitude already forces, unless the amplitude itself dominates the initial step. No lower bound of the same shape is asserted for g alone when d is large.

Proof: write s=Q_d(2u+b) with b=d mod 2, and start the interval of multiplier integers just beyond s=d. At any remaining prime d is a unit and the normalized lane offset is h=(1−d/s)/2. Its local admissibility is still an interval complement under the inverse function, with at most one boundary change in the odd case. Its Fourier coefficient norm and Weil correlation bounds are identical in size to those above, uniformly in d. Run the quantitative argument with the **full** middle-band product as the reference P, even if some primes have been removed. It already treated every nonempty subset of that product in the centered expansion; removing primes thus changes neither the differencing parameters nor the P^o(1) bound on the number of terms. The remaining local density is P^(−o(1)), by the same bounds on near-boundary primes and local counts. If no prime remains there is nothing to check. An interval of length exp(O(m/log log m)) starting at any integer, in particular just after the positivity threshold, therefore contains a valid choice. This is a uniform short-interval gluing result, distinct from the [complete-wheel amplitude bias price](https://github.com/eliottcassidy2000/math/blob/cf68a18b9dbdc68cf1124404fc9c11ceb9fdd7e4/research/gilbreath-wheel-amplitude-cost-sampling-exponent.md).
