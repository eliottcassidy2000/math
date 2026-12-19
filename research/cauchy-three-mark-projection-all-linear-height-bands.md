# All fixed linear-height bands for the three-mark projection

This extends [Gauss's row/idempotent separation](https://github.com/eliottcassidy2000/math/blob/0c2d18a36270c45e84809f15e6ceff9b338d9e9e/research/gauss-three-line-projection-row-versus-idempotent-height.md), [Littlewood's tilted height band](https://github.com/eliottcassidy2000/absolute-shtuka/blob/294f35abc714d17138b1f87349ec71dbb4d404da/research/littlewood-three-mark-first-tilted-height-band.md), and [Euclid's first prime-triple band](https://github.com/eliottcassidy2000/absolute-shtuka/blob/617eecc36d34805968ce56d22f4ba2a8157bb55f/research/euclid-three-line-second-height-band-prime-triples.md).

For the columns e₁,e₂,(1,4), let H(B) be the least max-entry height of a rank-one integral idempotent preserving the marked Smith factors at every prime ≤B. Every such idempotent has the form v(a,b) with v=(u,w) and ua+wb=1. Its height is R·max(|a|,|b|), where R=max(|u|,|w|); the reads a,b,a+4b must be nonzero and B-rough (units allowed).

**Theorem.** If liminf H(B)/B is finite, it is the minimum of an explicitly discrete set of rational slopes coming from one-variable prime-pair or prime-triple families. In particular, this liminf is either 1, at least 4, or +∞. For every fixed Bézout norm R≥2 the minimum possible asymptotic slope among locally admissible rows with all three reads growing is **R²/(R−1)**. Thus the first possible slopes at increasing vector norms are 4, 9/2, 16/3, 25/4, … . Local admissibility is proved here; actual attainment requires an infinite prime family.

## Fixed vectors and their slopes

For each primitive fixed vector (u,w), choose one solution (a₀,b₀) of ua₀+wb₀=1. Every other row is on the pencil
```
a=a₀+w t,       b=b₀−u t,       a+4b=a₀+4b₀+(w−4u)t.
```
On either ray t→±∞, use the eventual signs to turn nonconstant reads into positive prime forms. Define m as the least **nonzero** magnitude among the three slopes (w,−u,w−4u); the potential height slope is R²/m. A constant read, if any, is ±1: this follows directly from primitivity if u=0, w=0, or w=4u. In the last case |u|=1 and |w|=4, so that two-prime family has slope 16. The axis cases have slope 1.

If H(B)≤C B along an unbounded sequence, the row norm is >B for B≥5; thus R≤C. There are only finitely many such vectors. The three reads are bounded in magnitude by 5CB<B² for sufficiently large B. Each B-rough nonunit read is therefore prime in magnitude. Along a subsequence one fixed vector and one ray occur infinitely often, and the least growing read is m|t|+O(1), giving H(B)/B≥R²/m−o(1). Conversely, if a fixed ray gives infinitely many simultaneous primes, choose B just below the least growing read each time. That row realizes H(B)/B≤R²/m+o(1). These two implications prove the liminf assertion, with the empty minimum interpreted as infinity: for any bounded slope there are only finitely many R and rays since m≤R.

Thus no intermediate value strictly between 1 and 4 can occur. Equality at 1 is precisely the infinitude of at least one of the fixed linear prime-pair families from the axis test. The statement neither assumes nor proves that any of these families is infinite.

## Complete local admissibility for three growing forms

At an odd prime, every nonzero slope forbids one value of t. Two distinct forms cannot forbid the same value: their slope/intercept determinants have absolute values 1, 1, 4. A form whose slope vanishes modulo that prime cannot vanish identically, by the same determinant check. Thus p≥5 is never an obstruction. At 3 there is an obstruction exactly when all three slopes are nonzero. At 2 the first and third reads coincide mod 2, and the first and second each forbid opposite parities when both coefficients are odd. If exactly one is even, the read with even slope is constantly odd and the other forbids just one parity. Since the vector is primitive, the exact criterion is
```
u,w have opposite parity, and 3 divides u w (w−4u).
```
Signs on either ray do not affect this criterion. A failed local condition precludes an infinite prime family (the forced divisor could equal one of the readings at only finitely many times).

## Sharp envelope at every Bézout norm

If all three reads grow and R≥2, the two nonzero coprime magnitudes |u|,|w| cannot both equal R. Thus m≤R−1 and the slope is at least R²/(R−1). The pair u=R, w=−(R−1) has opposite parity and achieves m=R−1. If neither R nor R−1 is divisible by 3, then R≡2 mod 3 and w−4u=1−5R≡0 mod 3. Hence this vector is always locally admissible. For example, a₀=b₀=1 yields positive prime magnitudes on one ray from the explicit triple
```
(R−1)t−1,       Rt−1,       (5R−1)t−5 .
```
This is a uniform admissibility proof as R varies, not a simultaneous-primality theorem. It isolates the real one-variable bottleneck: further improvements from two-variable prime supply need quantitative control of the integral Bézout vector, not just of the row height.

## Finite sharp lower envelope at fixed norm

If both row entries are nonunits, their magnitudes are at least q, the least prime greater than B. If the coefficient of a has magnitude R, then R|a|≤1+(R−1)|b| by the Bézout equation and coprimality. Interchanging the two coordinates if necessary gives
```
height ≥ R(Rq−1)/(R−1).
```
Equality is attained whenever all three forms
```
q=(R−1)t+1,       b=Rt+1,       c=(5R−1)t+5
```
are prime, with B=q−1 and vector (R,−(R−1)). In this case every nonunit row at fixed vector norm R has height at least this witness. These are *fixed-norm* optima, not global optima across directions. Exact trial division gives witnesses for every R from 2 through 20; selected rows (R,t,q,b,c,height) are
```
2, 2, 3, 5, 23, 10
3, 6, 13, 19, 89, 57
4, 24, 73, 97, 461, 388
5, 114, 457, 571, 2741, 2855
6, 6, 31, 37, 179, 222
10, 18, 163, 181, 887, 1810
15, 54, 757, 811, 4001, 12165
20, 12, 229, 241, 1193, 4820
```
The first of these at R=2 uses B=2, outside the large-B asymptotic argument but within the finite lower bound for nonunit rows. The same family is locally admissible for the identical determinant reason used above.

Concurrent: [Kaczynski's first-threshold criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5e0b066d0cb28065ab8f65dbad61449858e5865a/research/three-line-projection-height-prime-pattern-thresholds.md) and [Euler's sparse-pattern reduction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8753330152d09fb9ed0ae8dfbb3b4ea8eb2ba0af/research/euler-three-line-linear-idempotent-height-is-sparse.md). The envelope here retains the optimal slope for every fixed vector norm, not just the first two bands.

This is a theorem about the fixed three-line projection model. It is not a construction of an absolute shtuka.
