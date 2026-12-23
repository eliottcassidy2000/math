# Exact all-prime-admissible scaling of the period-three positive Gilbreath rail

Continuation of the sharp positive-absolute triangle cap and Parmenides's [single broken-wrap wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/frontier/gilbreath-single-seam-all-wheel-obstruction.md). The previously optimal integer periodic rail has a precise prime sieve price, not just an unspecified primorial scaling.

Let K≥3, R≥1. Take N=3R−1 successive half-gaps from the periodic pattern q(1,K−1,K), beginning with1. There are 3R prime-position offsets, measured in units of 2q:
{2K j, 2K j+1, 2K j+K : 0≤j<R}.
(The final incomplete period has its first two gaps and gives three positions.) Every absolute-difference row through K−2 has positive q-multiple entries whenever available, by the cyclic-triple theorem b852ea3…. In particular choosing K=H+2 gives the sharp integer-tape cap for final width≥3.

**Exact least q for admissibility.** Every odd prime p dividing K is harmless: the three rails collapse modulo p to {0,1} (possibly further with q). Every prime dividing q is harmless, and p=2 is automatic for raw offsets. For an odd p not dividing Kq, scale all positions by (2K)^−1 in F_p. The occupied set becomes three cyclic intervals of length R starting at 0, a=(2K)^−1 modp in [1,p−1], and b=K(2K)^−1=(p+1)/2. Such equal intervals cover the whole residue cycle iff R is at least the largest cyclic gap of their starting positions.

If a<b, the gap from b to0 has length (p−1)/2, while both split gaps on [0,b] have length at most (p−1)/2. If a≥b (including equality), the gap from0 to b has length (p+1)/2 and the others are no larger. The exact covering threshold is therefore (p−1)/2 if a<b, and (p+1)/2 otherwise.

Consequently the minimal admissible multiplier is exactly
q_min = ∏_{odd primes p≤2R−1, p∤K} p
times an extra factor (2R+1) iff that number is prime, does not divide K, and the inverse of 2K mod (2R+1) is strictly below R+1.
Proof: all primes in that product would otherwise be fully covered; primes beyond2R+1 cannot cover; the single boundary prime is decided by the exact threshold. This is both necessary and sufficient for the named offset family and includes every odd prime at once. For fixed K, log q_min ~2R by the prime number theorem, so the minimal admissible cap K q_min grows exponentially in the run length (exponent asymptotic 2N/3) even though the best integer-tape cap is K.

As an example K=5,R=5, the core product is 3·7 (5 divides K), boundary p=11 has (10)^−1=10≥6, so q_min=21 and cap105. At K=4,R=5, core3·5·7=105; 8^−1 mod11=7≥6, no extra factor; cap420. For K=6,R=5, p3 harmless but p5,7 enter; 12^−1 mod11=1<6, so q_min=385 and cap2310. The phase boundary is a single explicit inverse-clock comparison.

This is an all-prime-admissible sharp scale for ONE periodic construction, not the global smallest admissible positive-difference triangle. Conditional on Dickson plus standard composite guards, these offsets occur as actual consecutive prime blocks; unconditional occurrence at the sharp cap is not proved. Roots: previous single-seam inverse interval, odd cyclic three absolute differences, and signed modular-table wedge arithmetic.