# The sharp four-tick Gilbreath reset has a two-lane roof

The [three-tick rectangle](https://github.com/eliottcassidy2000/math/blob/99dc1c39cfe917a39f25a51f7596c32371a3aba2/research/shannon-gilbreath-three-tick-great-grandparent-cap-and-binomial-cuts.md) uses four current sites, including the target. With four predecessor caps A,G,C,D, the four-tick rectangular answer, clipped at zero, is exactly

    R = min(A, G, floor((A+C)/2), floor((2A+D)/3), max(D,2C)).

If D=0, round R down to an even integer. The mixed roof max(D,2C) and zero-cap parity cannot be dropped. For example caps (12,12,0,2) give R=2 rather than 6; caps (2,2,2,0) give R=0 rather than 1. This is a *local* theorem, not a whole-prime-wall or improved width claim.

## Upper bound

Let the initial predecessor values be a,b,c,d and set u=|a-b|, v=|b-c|, w=|c-d|, e=|u-v|, f=|e-|v-w||. If the target reflects first and not on the next three ticks, its height is H=a-x-u-e-f, where x is its initial value. It is enough for upper bounds to drop x because x>=0. The new formal H0=a-u-e-f is itself realizable with x=0 whenever it is positive: the successive nonnegative remainders imply the required nonreflections. The A,G,(A+C)/2 bounds are the three-tick bounds because f>=0.

For the new fourth cap, use v<=u+e and w<=v+e+f, so a-d<=u+v+w<=3u+3e+f<=3(u+e+f). Thus 3H0<=2a+d. The sharper two-lane roof is

    H0 <= b-e-f <= b-|v-w| <= b-v+w <= c+|c-d| <= max(2c,d).

Here e+f>=|v-w| is the triangle inequality. For D=0 the formal height has even parity: reducing the four chronological predecessor values y_0,...,y_3 modulo 2, their XOR is d modulo 2 (the length-four Pascal column sum), so H0 agrees with d. This parity restriction at the maximal x=0 need not hold for a positive initial x.

## Sharpness

Write H for the displayed cap, with the even rounding if applicable. For H>0 choose an integer c_* in [max(0,2H-A), min(H,C)]. If D>=H, use any such choice and take d=H. Otherwise choose c_* in the narrower interval

    max(ceil(H/2), 2H-A) <= c_* <= min(C, floor((H+D)/2)),

and take d=2c_*-H. It is nonempty: H<=2C follows from the roof when D<H, 2H-A<=C from the three-tick cut, and 2H-A<=floor((H+D)/2) from 3H<=2A+D. The remaining ceiling/floor comparison is automatic if D>=1, and is the stated even rounding when D=0. Set (a,b,c)=(2H-c_*,H,c_*). Then all four cap constraints hold and u=v=w=H-c_*. With x=0 the actual target heights after the four ticks are a,H,H,H. Thus the upper bound is attained by one arithmetic-progression stencil with a choice of sign at its last edge.

## Finite check and ledger integration

A direct maximum over all 28,561 value quadruples in [0,12]^4, followed by four-dimensional prefix maxima, matched the formula at every rectangular cap. In the suffix ledger, use this branch only when the last reflection is at least four ticks ago. Older caps are nonincreasing, as is the rounded four-cap envelope (when D drops to zero the parity rule can only lower it). Keep the last three inadequate-age branches and take the minimum of the eligible two-, three-, and four-tick bounds for the older branches if desired. Each branch must charge its own remaining suffix. No parity-syndrome optimization is needed for this unmarked bound.
