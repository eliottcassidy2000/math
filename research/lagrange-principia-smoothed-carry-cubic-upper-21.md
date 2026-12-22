# Smoothing a carry tail cuts the cubic upper constant from 180 to 21

**Proved, for the unrestricted signed integer carry model:** with the critical boundary and cap of the [180 bound](https://github.com/eliottcassidy2000/math/blob/8af1d4a877ac51503534496bc74d15e06121d1c4/research/principia-critical-integer-carry-cubic-upper-180.md),
`limsup L_min(r)/r^3 <= 21`.
The proof still does not enforce the pinned phase or reach a Collatz conclusion.

## 1. Use the edge cap, not the cost of a sign reversal at each site

Keep the [integral greedy prefix and exterior functional](https://github.com/eliottcassidy2000/math/blob/7756f9f2c863384e868a5b2ceb77c211ec8e1791/research/principia-critical-carry-real-cubic-upper.md). Write b=17^r, a=64/81, lambda=log(81/64), D=17b+65, and let s be the first zero of the prefix. It has s+1 <= 12.1r eventually because limsup s/r <= log(17)/lambda < 12.1 (equivalently 81^121 > 17^10 64^121). All fixed carries are in [0,b]. The required linear functional of the tail, on polynomials p of degree less than r, is

    F(p) = -(64b/81) sum_{n>=1} a^(n-1) p(-n) - sum_{j=0}^s y_j p(j).

Put u=s+1, M=21r^3, I=[u,u+M] intersect Z, and w=ceil(sqrt(r)). Take independent real box coordinates x_j, supported on I, bounded by kappa b with kappa=49/50. The **candidate carry** is the moving average

    y_j = (x_j + x_{j-1} + ... + x_{j-w+1})/w.

This includes zero padding, so from just before the first cell to just after the last cell we have |y_j| <= kappa b and |y_{j+1}-y_j| <= 2 kappa b/w. Thus each new edge, including the two zero joins, satisfies

    |81y_j-64y_{j+1}| <= (17 + 128/w) kappa b.

The prefix edge into y_s=0 is unchanged. In contrast, an unsmoothed carry box pays 145 times its radius: two adjacent opposite extremes attain that cost. Do not smooth a finished moment witness, which would change its jet. Instead choose the original x_j to hit the target *after* smoothing.

## 2. The smoothed box still contains the full target jet

On the dual side the support is kappa b sum_{j in I}|Q(j)|, where Q(x)=w^(-1) sum_{h=0}^{w-1} p(x+h). Write S=max_[u,u+M]|p|. On the enlarged interval [u,u+M+w-1], Chebyshev extrapolation gives sup |p| <= S exp(2r sqrt(w/M))=(1+o(1))S. The [Markov polynomial derivative inequality](https://www.damtp.cam.ac.uk/user/na/people/Alexei/papers/markov.pdf), rescaled to the enlarged interval, gives sup |p'| <= 2(r-1)^2(1+o(1))S/(M+w-1)=O(S/r). Hence max_[u,u+M]|p-Q|=O(wS/r)=o(S) uniformly in p. If S_Q denotes the supremum of |Q| there, S_Q >= (1-o(1))S.

Use the Legendre reproducing kernel (diagonal bound r^2/M) to get
`int_u^{u+M}|Q(x)| dx >= M S_Q/r^2`.
Here there is no first-order grid-loss term of 2r S_Q: compare to the integrated **piecewise linear interpolant** of |Q|. For a unit cell the integral error is bounded by the variation of (|Q|)' on that cell. This follows by writing the chord slope as the mean derivative: the difference between the derivative and its mean is bounded by its oscillation. The sum of these errors is O(r sup|Q'|), since between zeros of Q and Q'' the derivative of |Q| is monotone, and jumps at zeros cost at most 2 sup|Q'| each. Constant and linear polynomials obey the same bound (with the identically zero Q'' omitted). Rescaled Markov gives sup|Q'|=O(S_Q/r), so the error is O(S_Q). Because the full grid sum is at least the trapezoidal sum (nonnegative endpoints), uniformly

    sum_{j in I}|Q(j)| >= (21r-O(1))S_Q >= (21-o(1))rS.

Finally charge the ramp by its distance to I, not as if every cell sat at the furthest tip. At distance d=u-j the Chebyshev bound is S cosh(2r sqrt(d/M)). Therefore after division by brS the ramp term is bounded by

    (1/r) sum_{d=1}^{s+1} cosh(2 sqrt(d/(21r)))
    <= int_0^12.1 cosh(2 sqrt(t/21)) dt + o(1)
    < 12.1 * (5/3) + o(1).

For the strict numerical inequality, the mean of the integrand is bounded by sum_{k>=0}(7/3)^k/((2k)!(k+1)) < 5/3, since 4*12.1/21<7/3. Sum through k=3 and bound the remaining terms by a geometric series using ratio at most 1/40 from the k=4 term onward. The exterior geometric term contributes O(bS): use sqrt(u+n) <= sqrt(u)+sqrt(n) and bound 2r sqrt(n/M) by lambda*n/2+2r^2/(lambda*M), leaving a convergent geometric sum. This part contributes o(1) after normalization. In all directions the target-to-support ratio is eventually below 1 because 12.1*(5/3) < 21*(49/50). Convex separation gives a box choice whose smoothed tail has precisely the target moments.

## 3. Integer lift and scope

Use the [exact quotient rounding](https://github.com/eliottcassidy2000/math/blob/ef477d3ba48560360df5f8c013ae5534f7f44c13/research/principia-critical-carry-integer-cubic-upper.md) on the **output** tail, not on the box inputs. Its first r Hasse marks are integral after subtracting the fixed integral prefix. Rounding the quotient by (z-1)^r adds at most 2^(r-1) to each carry error and at most 145*2^(r-1)=o(b) to the edge errors. The leading real edge bound is 17*kappa*b+o(b), leaving room under D. Support, both zero joins, and the full jet stay exact; the same signed digit lift applies. The window costs 21r^3+O(r) including the prefix, added moving-average width, and joins.

## Three archive draws

- [Tournament signal-processing comparison](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/04-computation/cayley_dsp_s90s.py): the explicit normalized box filter is the construction on the primal side; here its first difference has only two taps.
- [Lonely Runner overlap trapezoid](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/07-reflections/the-trapezoid-keeps-its-area.md): integrate the changing envelope instead of billing every site at the peak. Here it is a Chebyshev envelope rather than a literal tooth overlap.
- [Gilbreath near-sharp endpoint cooling](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/research/fermat_gilbreath_near_sharp_endpoint_cooling_binary_partitions_20261213.md): account for turns and endpoint joins separately; here a turn is charged to the derivative variation, not to the height of the whole curve.

The leading constant, exact pinned-phase lift, and any implication for an actual Collatz orbit remain separate questions.
