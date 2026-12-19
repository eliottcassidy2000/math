# Exact dyadic denominator cost of a marked second Fermat orientation

This extends the [offset sieve](https://github.com/eliottcassidy2000/math/blob/b56b5a8a0add091cf353358417e0fb866a670692/research/fermat-offset-full-square-table-large-sieve.md), the [growing angular fence](https://github.com/eliottcassidy2000/math/blob/b56b5a8a0add091cf353358417e0fb866a670692/research/fermat-second-orientation-growing-pell-fence.md), and the [Petersen/Berggren distinction](https://github.com/eliottcassidy2000/math/blob/b56b5a8a0add091cf353358417e0fb866a670692/research/level-five-sixty-golden-norm-fermat-and-rational-moore.md). The previous sieve tests existence of a square over local rings. Here the same point must lie on the exact rational circle, reproduce the marked dyadic coordinates, and satisfy a real angle constraint. The cost is measured in its *reduced common denominator*.

Let M be positive and even, D=M²+1, and fix 0<L<T with the rotation-angle interval [2 arctan L, 2 arctan T] taking (M,1) strictly into the eighth wedge. Put U=2^(a−1), a≥2. Impose x≡M, y≡1 mod 2^a in Z_2. Define V as the least positive odd integer v≥U/T with v≡−MU mod D. Then, as soon as V≤U/L and V²+U²<3U²(1+T^(−2)), the exact least denominator is

    d_min = (V²+U²)/D.

Both inequalities hold for all sufficiently large a, since V=U/T+O(D). In particular d_min=4^(a−1)(1+T^(−2))/D+O(U/T+D). The threshold is at fixed rung and arc; do not exchange these limits. The statement is for any D as above, prime or composite.

## Proof

Write the nontrivial rational point in the arc as (M+i)(v+iu)/(v−iu), with coprime positive u,v and L≤u/v≤T. Since D is odd, multiplication and division by M+i is invertible over Z_2[i]; the marked condition says the rotation is 1 mod 2^a in both coordinates. If u,v are both odd then the reduced real part of the rotation is even. If v is even and u odd then its real part is −1 mod 4. In the remaining case v odd and u even, the imaginary difference from zero is 2uv/(v²+u²), so its divisibility is precisely 2^(a−1)|u, and then the real difference −2u²/(v²+u²) is automatically deep enough.

Put Q=v²+u². Before reduction the numerators are
    X=M(v²−u²)−2vu,  Y=v²−u²+2Mvu.
Modulo the odd Q, v is a unit and X=2v(Mv−u). If a divisor g of Q divides X, then u=Mv mod g, giving D=0 mod g and Y=0 mod g. Thus the common cancellation is exactly g=gcd(Q,u−Mv), a divisor of D. Every marked point therefore pays d=Q/g≥u²(1+T^(−2))/D.

At u=U, v=V is coprime to u because V is odd. The condition v≡−Mu mod D is equivalent to u≡Mv mod D, hence Q≡0 mod D and the full cancellation D occurs. For any other candidate with u≥2U, the lower bound is at least 4U²(1+T^(−2))/D. With cancellation a proper divisor of D, it is at least 3U²(1+T^(−2))/D, since D is odd. Both lose by the hypothesis. All remaining candidates have u=U and full cancellation, so the least v is optimal. This proves the formula.

For example at F₂=17, a=6, and chart [1/32,1/16], the optimum is u=32, v=535 and d=16897, giving (65092,24833)/16897. It matches (4,1) mod 64 coordinate by coordinate. The only integral point in this wedge for the prime F₂ is still the canonical point, which is outside this rotated interval.

## Implication and remaining target

The same address at every finite binary precision can lie in any fixed open interior angular interval (take a closed subinterval) and still solve the exact equation over Q. Neither a second real direction nor arbitrarily precise finite binary matching in that direction forces a second integer direction. The exact growth above quantifies the missing integral-height step; the dyadic mark is a diagnostic chart, not a condition that actual second integral orientations must match. In particular it cannot exclude unmarked integral orientations. The decisive target remains producing a primitive integral (A,B) not in the signed/swap orbit of (M,1) for every Fermat rung n≥5. Gaussian unique factorization makes that target equivalent to compositeness: the canonical primitive representation uses only one conjugate above each rational prime power; if the norm is composite it has at least two distinct rational prime factors (a single prime power gives just one primitive orbit, but F_n cannot be an odd prime power of exponent >1: an even exponent makes F_n an impossible square between M² and (M+1)², and for an odd exponent e≥3 the factorization p^e−1 has the odd factor 1+p+…+p^(e−1)>1). Flipping one but not all conjugate choices then gives the other orbit.

Replay: [JavaScript checker](../04-computation/experiments/hadamard_fermat_marked_dyadic_height.js), 561,512 exact dyadic tests and 274 qualifying formula witnesses. Finite checks corroborate, rather than replace, the argument.
