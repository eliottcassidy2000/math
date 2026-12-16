# The forced four-phase Gilbreath rail has sharp primorial exponent one third

**Proved for admissible integer offsets.** Fix any positive d coprime to 15. Let G_d(n) be the least center g>d, with 15|g, such that n vertices starting at the named phase of the half-gap pattern g,g+d,g,g−d are admissible at every prime. Then

    log G_d(n) = (1/3+o(1)) n.

This closes the previous [one-third to one-half gap](https://github.com/eliottcassidy2000/math/commit/822badb871430fe08e943d041bdb5f82d3008482), even with d fixed in advance. It combines [the exact four-phase autocorrelation](https://github.com/eliottcassidy2000/abstract-structures/commit/8dfb598f163a0bc7ea0d056f2d02a7b66f4c626e) with the [reciprocal Fourier and iterated-CRT differencing proof for the alternating two-phase rail](https://github.com/eliottcassidy2000/math/commit/cbb5e2aaa8e324b88ba0def4e7a085ec48e5455b). The two named constructions have different forced primorial exponents.

## 1. Reciprocal transfer at a fixed initial phase

First take n=4m. For an odd prime p≤n write a_p for the least circular distance of 4^(-1) from 0 modulo p, so a_p is (p−1)/4 or (p+1)/4. Put L_p=max(0,p−m−a_p). Let Q be the product of odd primes p≤n with L_p=0, together with 3 and 5 if necessary; let P be the product of the other odd primes p≤n. For large n, the primes dividing fixed d belong to Q. The prime number theorem gives log Q~n/3 and log P~2n/3 because transition of L_p from zero is confined to O(1) around n/3.

Every p with L_p=0 forces g=0 modulo p by the autocorrelation: for g≠0 an entire interval pair already covers F_p. The singular address g=0 always passes, since it gives at most two offsets. This proves the lower bound Q|g. Now set g=Qu. At any p|P the nonzero-u phase is

    h=(2+d/(Qu))/4 in F_p,

and it passes iff h lies in the symmetric cyclic interval {−(L_p−1),… , L_p−1}. The missing h=1/2 is outside that interval: it would give a flat arithmetic progression with n≥p offsets, hence no allowed starts. At u=0 the singular address passes. The local mean ρ_p is therefore 2L_p/p. Crucially, the *same named phase* is used at every prime. No local rotation of the four gaps is allowed in this argument.

## 2. Why a subexponential multiplier is enough

For the indicator f_p and its centered form f_p−ρ_p, finite additive Fourier expansion of the single interval shows that away from u=0 the latter is −1/p plus a combination of exp(2πi c/(p u)), c≠0, with total coefficient norm O(log p). The factor d/(4Q) is a unit at all p|P and just permutes nonzero frequencies. For any bounded number k of shifts distinct modulo p the complete correlation is O_k(√p (log p)^k): expand the factors and exclude the k poles; any term containing a nonzero frequency has at least one uncanceled simple pole and satisfies [Weil's rational-function bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/). The all-constant term contributes at most p^(1−k), and restored pole positions cost O_k(1) before the Fourier norm. At colliding shifts use the trivial bound p. These are exactly the local hypotheses of the [centered-mask CRT argument, §2](https://github.com/eliottcassidy2000/math/blob/cbb5e2aaa8e324b88ba0def4e7a085ec48e5455b#2-uniform-cancellation-on-any-nonempty-set-of-centered-local-masks); the ratios p/n are bounded away from zero and infinity, so its proof is unchanged.

For clarity the ingredients of that argument are: for a subset of middle primes with small product, CRT gives zero complete mean and a remainder shorter than one period. Otherwise, divide it into O_ε(1) blocks of products at most P^(ε/3), reserving a final block of size between P^(ε/4) and P^(ε/3). Remove the other blocks by Cauchy–Schwarz at shifts equal to their periods times h, with 1≤h≤P^(ε/3). In the final block any shift difference has a coefficient coprime to the block product, so the fraction of shift choices with a large common-prime collision is P^(−c_ε+o(1)), by counting solutions modulo each bad subproduct and taking a union bound. Good choices use the local square-root bound at all but a small product of colliding primes, and the final period is much smaller than the interval length H=floor(P^ε). Hence each nonempty centered subset has sum O(H P^(−c_ε)) on 1≤u≤H. Constants need not be uniform as ε→0.

The noncentered term has density ρ=∏ρ_p=P^(−o(1)): the thin interval of width n/(log n)^2 above n/3 contributes only O(n/log n) to −log ρ even by counting integers, and every remaining local density is ≫1/(log n)^2. There are P^o(1) centered subsets, so some positive u≤P^ε passes all p≤n. Choose n large so Qu>d. Larger primes cannot be covered by n points; at 2 choose the start odd. Thus log g≤log Q+ε log P+o(n) for each fixed ε>0. Together with Q|g this proves the claimed exponent. An arbitrary n follows by extension to the next multiple of four for the upper bound and truncation to the preceding multiple of four for the lower bound.

## 3. Uniform amplitude: the forced primes and the height bill

Inspired by the [uniform-amplitude improvement for the two-phase rail](https://github.com/eliottcassidy2000/math/commit/e0905a3f5f2b32fc3a5f5a8b9ba3bee71d976600), there is a corresponding uniform statement here. Keep n=4m and gcd(d,15)=1 but now allow d to vary arbitrarily. Let Q_d contain the former forced primes Q and additionally every p≤n with p|d, and let P_d contain the remaining odd primes through n. Then

    log G_d(n) = max(log d, log Q_d) + o(n),

with an additive error uniform in d. Indeed when p|d and g≠0, the four phase lanes reduce to one straight arithmetic progression, covering that p. Thus Q_d|g is necessary, as is g>d. Conversely, set g=Q_d u and choose u in an interval beginning just above d/Q_d. Fix any ε>0. If P_d≤exp(εn), an interval of one complete P_d period suffices (u=0 locally always passes); if P_d>exp(εn), take H=floor(P_d^ε). Here each local prime is still comparable to n, ∑_(p|P_d) −log ρ_p=o(n)=o(log P_d) uniformly, and the very same complete-correlation and differencing estimates apply. The differencing argument is uniform in the start of the interval, since the periodic complete sums and the interval remainders are unchanged by translation. Hence in either case one may take g≤d+Q_d exp(O(εn)). Letting ε decrease proves the additive uniform estimate. The additional primes are not an independent height surcharge when d is already larger than Q_d; the logarithmic price is the maximum, not a sum.

**Prime realization remains conditional.** The CRT omission construction in the [prior four-phase note](https://github.com/eliottcassidy2000/math/commit/822badb871430fe08e943d041bdb5f82d3008482) plus Dickson would give consecutive primes. This result proves only the least exponential cost for integer offsets to pass every wheel. It does not settle Gilbreath.
