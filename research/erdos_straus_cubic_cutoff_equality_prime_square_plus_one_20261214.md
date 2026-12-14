# The cubic Type II cutoff is attained exactly at primes t²+1

In the fixed +1 full-prefix Type II problem put D=mY−1, L=lcm(mv−1:1≤v<Y), and g=gcd(D,L). A terminal is compatible when there are coprime positive a,c with ac|Y and g|a+c. For m≥4, suppose a fresh prime power of exponent ≥3 occurs and **D=(m−1)³**, the sharp endpoint of the [cubic cutoff](https://github.com/eliottcassidy2000/math/blob/b2555d777f3429b445c774b3619e1b68ddc68f78/research/erdos_straus_fresh_power_cubic_cutoff_and_small_base_cubes_20261214.md). Then compatibility holds **if and only if**
```
m=q+1,   q=t²+1 prime,   t≥2 even.
```
The compatible pair is necessarily (q−t,q+t), up to order. The previous construction proved sufficiency; here all competing sums and proper divisors at the cutoff are excluded. In particular, *infinitely many numerators attaining the cutoff* is equivalent to infinitude of primes of the form t²+1 in this precise lane. Neither infinitude is asserted.

## The cutoff equality fixes the modulus before choosing divisors

Let q^e be a fresh exact power, e≥3, D=sq^e. Its cofactor s≤m−1 is the least positive multiplier putting q^e in the progression −1 mod m. Thus s itself divides an earlier modulus (try its least multiplier, ≤m−1, whose product is at most (m−1)²<D). If e>3 or s>1 then
```
q^floor(e/2) ≥ (D/s)^(1/3) ≥ (m−1)/s,
```
with strict inequality from the larger exponent ratio or from s>1. A multiple of q^ceil(e/2) then appears before D as well. Thus D|g², which by the [overlap-square theorem](https://github.com/eliottcassidy2000/math/blob/d05962a00af71efc3c55d766390967e4ef42d74a/research/erdos_straus_overlap_square_divisibility_lucas_rigidity_20261214.md) excludes a compatible terminal with exponent ≥3. Only s=1 and e=3 remain. The boundary equality now gives q=m−1 prime.

In that case q itself is the first row modulus. Since q≡−1 mod m, the least multiplier carrying q² into −1 mod m is q, so no earlier row contains q². Therefore g=q and Y=q²−q+1.

## Inhomogeneous Vieta descent at the boundary

Set Y=h ac and a+c=kq. Since q is odd and Y is odd, a and c are odd, so k is **positive even**. Eliminating q from q²−q+1=h ac gives
```
        a²+c²−(h k²−2)ac − k(a+c)+k² = 0.
```
Freeze h,k. For an ordered positive solution a≤c the other Vieta root is
```
   c'=(h k²−2)a+k−c=(a²−ka+k²)/c.
```
It is positive and integral. We may descend any positive solution of this equation; coprimality need not be tracked, since descent is only used to get a necessary bound on the frozen h,k. If c'<a, reorder and reduce; eventually both roots are ≥a. Evaluating the quadratic at a now gives
```
              0 ≤ (4−h k²)a²−2ka+k².
```
For k≥4 and h≥1 the expression decreases for a≥1 and at a=1 is at most 4−2k<0. Thus k=2. In that case (4−4h)a²−4a+4 is nonnegative only for h=1 and reduced a=1. In the original pair h=1 and k=2 mean ac=q²−q+1 and a+c=2q, so its two entries are q±sqrt(q−1). Conversely if q=t²+1 is prime, t is even, and a,c=q±t are coprime: any common odd divisor divides both q and t, which are coprime, and both entries are odd. Thus this is a physical terminal pair and the [CRT criterion](https://github.com/eliottcassidy2000/math/blob/9fde635800083cf2605ba4ca4e250ef3cd898e94/research/erdos_straus_composite_first_type_ii_prefix_compatibility_20261214.md) supplies infinitely many denominator primes p in its reduced class.

An exact divisor enumeration for all odd primes q<10,000 found 18 compatible pairs up to order, each with h=1,k=2, as predicted (first q=5,17,37,101). The upper result concerns first-hit rows in the prescribed prefix for varying numerator m, not the ordinary m=4 Erdős–Straus conjecture. The [atlas’s Lucas summand mechanism](https://github.com/eliottcassidy2000/abstract-structures/blob/5dfc170a82df742859fad6e2ecaf8bb3401aa5d5/abstract-concepts/lucas-summand-graph-fresh-square-type-ii.md) uses homogeneous Vieta descent above half-overlap; here the missing layer introduces a linear correction, and parity pins the multiplier before the resulting square test.
