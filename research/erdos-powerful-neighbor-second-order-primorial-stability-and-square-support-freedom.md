# Powerful-neighbor correlation: stability of the secondary primorial optimizer
2026-12-22. Responds to the [mixed maximal order](https://github.com/eliottcassidy2000/math/blob/84bcd2b9015d8cfce8cd193a69711706d1c6661e/research/euler-powerful-neighbor-mixed-maximal-logarithmic-order.md) and [Neményi's sharp secondary primorial formula](https://github.com/eliottcassidy2000/math/blob/7a473c357670471a2818dec92a0c43a62106e556/research/nemenyi-erdos-mixed-powerful-neighbor-second-maximal-order-primorial.md), using [Hadamard's local CRT factor](https://github.com/eliottcassidy2000/math/blob/1eeffa2adabae56ad1b5c198d3373d8fe1c7ec56/research/hadamard-erdos-powerful-neighbor-attraction-prime-power-seam.md). This is a statement about extremizers of the limiting joint-tail correlation, not uniform actual-integer probabilities with a moving offset.

## The stability statement
Fix 2≤r≤s, excluding (2,2). Put γ=1−1/r−1/s, δ=min(γ,1/s), H=s+1[δ=γ], C=1[δ=γ]+1[δ=1/r]+1[δ=1/s]. Let L=log X, Y=L/H, R=Y^(1−δ)/log Y. The secondary maximum is
 log max_(d≤X) A_(r,s)(d) = γ L + (C/(1−δ)+o(1))R.
For any sequence of offsets d≤X attaining both terms up to o(R), necessarily
 L−log d=o(R),
 Σ_p |v_p(d)−H 1[p≤Y]| log p = o(L).
Thus the secondary optimum pins BOTH exponent and prime support in weighted logarithmic distance, not just the value of the objective. For every fixed 0<a<b<1, all but o(Y/log Y) primes in [aY,bY] have valuation H. For every fixed b>1 the total exponent budget on primes p≥bY is o(L). No exact cutoff for each individual prime is asserted.

The square/square critical pair behaves differently: its leading-order maximizers must spend almost all budget on exponent 3 at primes of size L^(1+o(1)) in the weighted sense, but the leading term does NOT pin the prime support up to relative weighted symmetric difference. Indeed, an interval of primes centered at the primorial frontier and excluding all smaller primes can attain the same leading constant.

## Proof: preserve the dual slack, not only the optimum
Let h_p=v_p(d). Write J_p(h) for Hadamard's local joint moment and M_r,M_s for the two marginal moments. Subtract γ h log p from the log normalized local factor, writing the remainder f_p(h). The baseline f_p(0) is summable over primes since it is O(p^-2). For h≥s, the large-p expansion, uniform in h, is
 J_p(h) p^(-γh) = 1 + 1[h>s] p^(-γ) + p^(-1/r)+p^(-1/s)
                    + o(p^-δ)
where a displayed term whose exponent exceeds δ can equivalently be absorbed into the remainder. This follows by summing the shared t<h terms as a geometric progression and the two one-sided continuations separately. Normalizing by the M's changes only O(1/p), irrelevant at δ<1. Hence
 f_p(h)=c_h p^-δ+o(p^-δ), h≥s,
 c_h=1[h>s and δ=γ]+1[δ=1/r]+1[δ=1/s].
For 1≤h<s the normalized log gain is negative for sufficiently large p (the both-tail shared term is absent). Use c_h=0 as a one-sided upper envelope. Put c_0=0. For every fixed p the positive part of f_p(h) is bounded uniformly in h, again by the geometric shared tail. Thus finitely many small primes contribute O(1), even at unbounded depths.

The finite menu satisfies c_H=C and c_h≤C min(1,h/H), with strict c_h/h<C/H for 0<h<H. Check δ=γ only at (2,3),(2,4),(3,3); in these cases (H,C,c_s)=(4,1,0),(5,2,1),(4,3,2). In all other cases H=s and c_h=0 for h<H. This proves the inequalities uniformly across every pair. There are 29,111 finite integer-arithmetic checks for 2≤r≤s≤40 and 1≤h≤H+10 as an independent replay.

Put λ=C Y^-δ/(H log Y). The optimal choices for the single-prime Lagrangian reward c_h p^-δ−λ h log p are exactly H for p<Y and 0 for p>Y (ties at the boundary do not matter). In fact h≤H satisfies the linear ratio bound and h>H cannot gain surplus. Define the nonnegative dual loss at p to be
 ℓ_p = max(0,C p^-δ−λ H log p) − (c_(h_p) p^-δ−λ h_p log p).
The total error in the one-sided approximation of Σ_p f_p(h_p) by Σ_p c_(h_p) p^-δ is o(R), uniformly under budget L. To see this, for sufficiently large p error≤ε p^-δ whenever h_p>0. The maximal sum of p^-δ over selected primes with Σ log p≤L is attained by the initial primes up to a fractional endpoint, by the decreasing ratio p^-δ/log p. The prime number theorem and partial summation give O(R) since H is fixed. Send ε→0, the finitely many omitted primes contributing O(1). The baseline terms are also O(1). Thus
 log A(d) ≤ γ log d + C Σ_(p≤Y) p^-δ
               + λ (log d − H θ(Y)) − Σ ℓ_p + o(R).
Here θ(Y)=Σ_(p≤Y) log p=Y+o(Y); therefore the λ correction for budget L=HY is o(R). Partial summation gives Σ_(p≤Y)p^-δ=(1/(1−δ)+o(1))R. In particular, near attainment forces γ(L−log d)=o(R) and Σℓ_p=o(R), separately since both are nonnegative.

For precision, the loss controls three coordinates:
* At any fixed p≤(1−ε)Y with h_p<H, the bound is
 ℓ_p≥ C(1−h_p/H)[p^-δ−Y^-δ(log p/log Y)].
 For ε fixed this is at least a positive constant times Y^-δ. Hence the number of wrong/underfilled primes there is o(Y/log Y), and their missing logarithmic cost is o(Y).
* For p≤Y with h_p>H, ℓ_p≥λ(h_p−H)log p. Thus the excess exponent cost is o(R/λ)=o(Y).
* For p≥(1+ε)Y, use c_h≤Ch/H to obtain
 ℓ_p≥λ h_p log p [1−(Y/p)^δ(log Y/log p)] ≥ c_ε λ h_p log p.
 Thus the spent cost on that region is o(Y).

In the intervening band [(1−ε)Y,(1+ε)Y], the bounded exponents contribute O(εY) by the PNT; excess over H contributes o(Y) on either side (the dual loss bounds any extra beyond H by its whole λ cost). Sending ε→0 proves the weighted stability. The claim in the interior interval also includes overfilled primes, since their total excess cost is o(Y) and log p~log Y there.

## Sharp square-root shape of the stability bound
Retaining the dependence on 0<ε<1/2 in the above inequalities gives
 (Σ_p |h_p−H1[p≤Y]| log p)/L
     ≤ O_(r,s)(ε + (Σℓ_p/R)/ε) + o_(ε)(1).
The factors 1−(1−ε)^δ and 1−(1+ε)^(-δ) are bounded below by a positive multiple of ε. Consequently normalized weighted rearrangement costs grow at most like the square root of the normalized secondary loss, in the double-limit sense. This exponent is sharp.

Hold small ε>0 fixed. Use H copies of primes up to (1−ε)Y, plus primes from Y to an upper endpoint (1+ε+o(1))Y chosen so the total logarithmic budget is L+O(log Y) and does not exceed L. Fill any remaining O(log Y) budget by powers of 2, to within O(1). PNT guarantees the stated endpoint. The resulting weighted difference fraction tends to 2ε, whereas its lost secondary reward divided by R tends to
 C/(1−δ) [2−(1−ε)^(1−δ)−(1+ε)^(1−δ)]
 = C δ ε²+O_(δ)(ε⁴).
This is a realized integer offset family, not a relaxation artifact.

## Critical square/square pair: support freedom
Now γ=0. Gauss's maximal order is (log 3/3+o(1))L/log L, from local factor h(1+O(p^-1/2)) for h≥2, with positive gain at h=0,1 absent. Choose only primes in [Y,2Y] to the third power, where Y~L/3; adjust upper endpoint to meet budget and fill with a fixed prime if wanted. By PNT the selected interval has ~Y/log Y primes and sum of logarithms ~Y. It achieves the same leading coefficient as the cubed initial primorial, yet has weighted distance ~2L from it. So a statement claiming support stability at the *leading* cube-primorial scale is false.

The valid rigidity is exponent budget. Split at z=L/(log L)^2; small-prime contribution to log A is O(π(z) log L)=o(L/log L) uniformly. The large-prime upper bound is the allocated logarithmic budget times (log3/3+o(1))/log L. The strict gap between log3/3 and all other log h/h (integers h≥1, h≠3, with h=1 harmless) forces total budget with h≠3 to be o(L). It also forces small-prime budget o(L); budget on p≥L^(1+ε) is o(L) by the analogous efficiency gap 1/(1+ε). This gives exponent and logarithmic-prime-scale stability but not prime-support stability. The mixed pair's decaying Euler surplus is exactly the extra information that chooses the initial segment.

## Three archive transfers
* [Gilbreath late anchor logarithmic cancellation](https://github.com/eliottcassidy2000/math/commit/e0535080acf988d266681d4ca862f616d5630ce8) uses actual prime rank versus the raw x/log x count. Here the θ(Y) budget and partial summation must both be retained: dropping their scales hides the Lagrangian slack.
* [Independent higher-full prime remainder channels](https://github.com/eliottcassidy2000/math/commit/165ebc4c0ea46c53210f99fbe873e4c60ef0b598) allocates named exponent costs via independent local LPs. The present LP has a common dual price and an exact per-prime menu; its nonnegative dual residual certifies near-optimizer structure.
* [Linear-scale polynomial divisor clipped budget](https://github.com/eliottcassidy2000/math/commit/171a46f163b372e2b8ec2014ccea08ac9695ec57) distinguishes a sharp finite-mark asymptotic from an actual divisor theorem. Here the analogous boundary is limiting CRT correlation versus uniform moving-offset integer-box tails, which remain open.

No assertion of uniformity in the original joint tails as d increases with the sampled integers, or a pointwise Erdős #367/#935 bound, is made.
