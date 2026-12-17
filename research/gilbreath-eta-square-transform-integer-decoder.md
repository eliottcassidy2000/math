# The eta-square transform has an exact finite-depth Gilbreath decoder

The [24 atlas](https://github.com/eliottcassidy2000/numerology/blob/3be8ec05dd525565bb31683848c0dae3c0077965/24/mondrian-rigid-contact-graph-and-pentagonal-eta-square.md) connected p²≡1 mod24 to the pentagonal index Q(p)=(p²−1)/24 for primes p>3. This does not commute with the prime-gap absolute-difference operation, but it permits an exact integer read over a quantifiable depth range.

Let a finite interval of consecutive primes >3 have endpoints P,P+R. Let D denote forward adjacent absolute difference, and let t≥1. At every cell of the t-th row,
```
|24 D^t Q(p) − (2P+R) D^t p| ≤ 2^t R²/8 .
```
Thus if 2P+R>2^(t−2) R², dividing the transformed row by (2P+R)/24 and rounding to the nearest integer recovers the original row *exactly*, not just its parity or signs. This is a literal observation of a finite cone, not a proof of the leading wall from prime 2.

**Proof.** Write p=P+c, with 0≤c≤R. Subtract the affine part with slope 2P+R and the constant giving the centered residual. Pointwise,
```
24Q(P+c) − [(2P+R)c + P²−1−R²/8]
 = c² − Rc + R²/8 ∈ [−R²/8,R²/8].
```
The choice of slope and constant minimizes the maximum error of an affine fit on the whole interval: at c=0,R/2,R the second difference of any affine function vanishes, but that of the quadratic is R²/2, so the maximum error must be at least R²/8. The operator D ignores a common additive constant, commutes with positive scaling, and is 2-Lipschitz in the sup norm because ||a−b|−|a′−b′||≤|a−a′|+|b−b′|. Iteration gives the displayed bound. Strictness in the decoder inequality removes half-integer ties.

**Why the rounding is necessary.** The actual consecutive primes 47,53,59 have a zero second absolute difference. Their Q-values are 92,117,145, whose second absolute difference is 3. More generally, with any three-term progression of step g the Q-apex is g²/12, not zero. And simply transporting the parity is false in that same actual prime example. The nonzero fine read is a curvature effect; the marked scale still lets the decoder recover the exact zero.

**Comparison with the phase atlas.** Here the mark is the pair of endpoint coordinates and the move is quadratic reparametrization, not deletion of the named sensor. The [constant-phase prime tape card](https://github.com/eliottcassidy2000/abstract-structures/blob/731bba8193bed51c3a8523a8dc2d0bebb1853d9a/abstract-concepts/constant-phase-potential-for-branching-prime-tapes.md) likewise keeps an address before projecting, but controls cumulative drift rather than a sup-norm perturbation. This decoder does not force any condition at a prime wall without control of t relative to R and P.
