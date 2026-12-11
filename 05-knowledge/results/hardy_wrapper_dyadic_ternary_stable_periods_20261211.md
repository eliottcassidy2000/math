# Exact stable periods for the singleton strong-wrapper tower

This addresses the repeated wrapper, not the independently programmable [pad family](hardy_strong_wrapper_full_ternary_address_20261211.md). Start from the singleton polynomial P=x. Iteratively apply
```
(Lf)(x) = x² f(x) + x(f(x+1)−f(x−1)).
```
Write H_t=(L^t P)(1), the Hamilton count after t wraps. Its **least eventual periods** are:
* modulo 2^e: 1 for e≤2, and 2^(e−2) for e≥3;
* modulo 3^e: 1 for e=1, and 2·3^(e−2) for e≥2.

The estimates also give a transient of at most e steps at 2 and 2e−1 at 3. The latter transient bound is attained by the computed singleton examples through e=8; we do not assert all-depth sharpness of the transient.

## Finite operator and splitting

Work on vectors of function values on the cyclic grid of residues mod p^e. This is an exact model for integer polynomials evaluated modulo p^e. It is also valid to store (L P)/3 mod 3^(e−1) on the **larger** grid mod 3^e when this quotient is integer-valued; no descent to the smaller grid is assumed.

At p=3 the rows x≡0 are zero modulo 3. After one step, the remaining pairs (3j+1,3j+2) therefore evolve by the 2×2 all-ones matrix. Thus L²(L−2)=0 mod 3. At p=2 the even rows are zero mod 2; after one step the remaining odd readings are fixed by L, so L(L−1)=0 mod 2. For precision p^d these identities give annihilating polynomials x^(2d)(x−2)^d or x^d(x−1)^d, respectively. The two factors are comaximal over Z/p^d. Bézout splits the free ambient module into a transient and a stable summand. On the stable summand L is invertible, and reduces to 2I at 3 or I at 2 by the displayed modular identities. The transient is killed by 2d or d steps. Since the summands are direct, any divisibility by p in the ambient also holds internally on either summand.

## Ternary period

For any odd integer polynomial P, LP has every value divisible by 3: in the three residue classes the oddness gives P(0)=0 and P(−1)=−P(1). Use (LP)/3 as the initial state at precision 3^d with d=e−1. On the stable part L=2I mod 3, so L²=I+3B and its order divides 2·3^(d−1). Adding the initial division step gives the transient bound 2e−1.

For the singleton, H₃ and H₄ are opposite nonzero multiples of 3 modulo 9. Thus every eventual period is even. At e≥3, consider an odd t≥2e−1 and let s be the stable state of (L^tP)/3. At precision 9 on the normalized state, the proven bound shows
```
((L²−I)s)(1) ≡ (H₇−H₅)/3 ≡ 3 (mod 9).
```
Indeed t≥5 is odd and the stable normalized period mod 9 divides two times three; the displayed residue of B s modulo 3 is constant at all odd stable times: L² acts as I mod 3 and commutes with B. Hence it may be evaluated at t=5 after reduction to precision 9. Now
```
((L²)^(3^(d−2))−I)s ≡ 3^(d−1) B s  (mod 3^d).
```
The right side is nonzero at coordinate 1. The claimed period cannot lose a factor of three, proving its exactness. The initial values used here, H₃=123, H₄=1479, H₅=23955 and H₇=12725547, follow directly by the finite recurrence.

## Dyadic period

On the stable part work first mod 4. A vector y there is Lz for another stable vector z, and z≡y mod 2. The even rows of y vanish mod 4 at x≡0 mod 4; at x≡2 mod 4 they equal twice the sum of the neighboring odd entries mod 4. Thus for each pair of adjacent odd sites on either side of x≡2 mod 4, the odd outputs of Ly are
```
(y_i,y_j) ↦ (−y_i+2y_j, 2y_i−y_j)  (mod 4).
```
The square is the identity. Stable even entries are determined by the odd entries mod 2, hence L²=I mod 4 on the full stable part. The singleton has all odd entries equal mod 2, so on its stable state s, (L−I)s lies in 4S, where S is the stable summand. It follows that (L²−I)s lies in 8S, since L+I is zero mod 2 there. Squaring successively gives the period bound 2^(e−2) for e≥3, and period 1 mod 4.

For e=3, H₁=3 and H₂=15 differ mod 8, persisting after the short transient (equivalently compare H₃ and H₄). For e≥4 the single comparison H₆−H₄≡8 mod 16 suffices. Both times are on the stable part mod 16 and successive even comparisons are equal mod 16 since L²=I mod 4 and its displacement on s is divisible by eight. Thus for an even stable time t≥e, (L²−I)s has a coordinate of valuation three, at x=1. Put L²=I+4D. On this state, for any j≥0,
```
((L²)^(2^j)−I)s ≡ 2^j (L²−I)s  (mod 2^(j+4)).
```
All higher binomial terms have at least one extra power of two since D s∈2S. Taking j=e−4 rules out halving the period bound.

## Replay of the least eventual epochs

Compute the first 2*period+transient-bound iterates on the residue grid, test every divisor of the predicted period against the last two periods, then slide the epoch backward until it fails. For p=3 and e=1,…,8 the least epochs are 1,3,5,7,9,11,13,15. For p=2 and e=1,…,9 they are 0,1,1,1,1,3,3,4,4. The exact period proof above does not depend on these scans.
