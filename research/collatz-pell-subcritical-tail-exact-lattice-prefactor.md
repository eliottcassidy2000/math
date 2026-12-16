# The rare Pell survivors have a phase-dependent leading coefficient

This refines the [sharp-order subcritical tail](https://github.com/eliottcassidy2000/math/blob/d58a785f59110bd501aee64fb539b41357a0cc77/research/collatz-square-marked-pell-transition-sharp-tails.md). Keep both marked length-32 joins on a complete exponent bank sufficiently high for the coefficient test to equal the actual first-drop test. With r extra shortcuts and initial credit A, let c=log₂3 and write the loss increments as 1 and 1−c. The bank gives every r-bit word exactly once. The result below counts this bank, not the orbit of any fixed integer.

Assume a=A/r stays in a compact subinterval of (0,1−c/2). Put
```
p=(1−a)/c,   m=floor((r−A)/c)+1,
δ=A−(r−cm),   ρ=(1−p)/p .
```
Then 1/2<p<1/c and 0<δ≤c. Let F_p(u) be the probability that an infinite walk with increments 1−c (probability p) and 1 (probability 1−p) stays **strictly above −u** at every positive time. The exact leading form of the surviving fraction is
```
[ 2^(−r) binom(r,m) ] · [ Σ_(j≥0) ρ^j F_p(δ+cj) + o(1) ].
```
The error in brackets is uniform throughout the stated compact range, including varying offsets δ. The coefficient is bounded away from zero there. Unlike the order-of-magnitude law, this keeps both the endpoint lattice offset and the correction for crossing before that endpoint.

## Proof

If the total odd count is m+j, then the terminal loss is r−c(m+j), lying δ+cj below A. A tape survives exactly when its **reversed** partial losses are all strictly above −δ−cj, because the original loss at a cut is the terminal loss minus the reversed suffix loss. No endpoint with odd count below m can survive.

Conditional on m+j odd steps, any fixed initial part of the reversed tape is drawn without replacement from that odd/even inventory. For every fixed j and length h, that distribution approaches h independent draws with odd probability p, uniformly in the compact range. This comparison is in total variation on the finite words, so it is uniform even when δ is at or near a possible prefix value.

To pass from h positions to an infinite suffix test, use exponential decay rather than a continuity assertion about the barrier. Under the conditional law, for any sufficiently small θ>0 the exponential moment of minus a prefix sum of length l is at most
```
[(1−p_r)e^(−θ) + p_r e^(θ(c−1))]^l,   p_r=(m+j)/r.
```
This is the elementary symmetric-mean bound for sampling the positive exponential weights without replacement. For any fixed finite set of j's, the bracket is bounded by q<1 uniformly for large r, since the tilted mean loss a is bounded away from zero. Markov and a union bound show that a barrier failure after h costs at most q^(h+1)/(1−q), uniformly in δ. The same proof works for the infinite independent walk. Thus each conditional survival converges to F_p(δ+cj), with a uniform error.

The mass at m+j divided by the mass at m is a product of j adjacent binomial ratios. It converges to ρ^j for fixed j and is bounded by a fixed geometric sequence uniformly for all j since p is bounded away from 1/2. Truncate the j-sum, pass to the limit in its finitely many terms, then remove the truncation. This proves the formula. Finally an initial run of d even steps, followed by no negative excursion of size d, has uniformly positive probability for large fixed d using the same exponential bound; hence the coefficient does not vanish.

## The offset matters

For fixed p in this range, F_p has an actual jump as the allowed deficit passes c−1: one odd step reaches exactly −(c−1), and the walk thereafter has positive probability never to move below that value. This event is rejected by the strict barrier at equality and accepted just above it. Every term of the displayed sum is nondecreasing in δ and the j=0 term has this jump. Thus the additional leading factor is genuinely sensitive to the lattice offset even after the binomial endpoint mass has been factored out. No claim is made that a specified integer sequence of rungs visits every offset.
