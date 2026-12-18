# Exact positive-grid span of a double spectral notch

The [named-gap clock](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b31cd2e54a7814ea61f7b1dcd99baa78d89357c6/sources/split-witt-artin-exact-grid-root-budget.md) gives the continuum lower bound 2π/v for a double zero and the grid upper bound by convolving two simple notches. The gap between those bounds can be decided exactly for **every** mesh phase.

Let theta=vh with 0<theta≤π/2, and let L=ceil(2π/theta). The minimum span in grid steps for a positive probability clock with a zero of order at least two at v is:
```
L,     if L is even;
L,     if L is odd and L tan(L theta/2) ≥ tan(theta/2);
L+1,   otherwise.
```
Thus the continuum bound rounded up is not always attainable, even at exact rational mesh angles. This is also the exact minimum degree of a nonnegative-coefficient multiple of the square of z²−2 cos(theta) z+1. Positive rescaling of z gives the same answer for a nonreal root pair of any radius. For theta≥π/2 but theta<π the square itself has nonnegative coefficients and degree four. For context, [Kepka and Korbelář, Theorem 2.9](https://arxiv.org/abs/1210.6868) give the general power bounds ceil(kπ/theta) and k ceil(π/theta); the following calculation decides between the two possibilities when k=2.

## Reduce the double zero to a planar convex hull

A clock of span n has polynomial P with nonnegative coefficients on 0,…,n. Reflecting the coefficients preserves both vanishing conditions because the conjugate notch also vanishes to second order. Averaging P with its reflection gives a nonnegative symmetric clock without changing the conditions. Remove the harmless phase exp(i n theta/2). For symmetric clocks the two real requirements are that the mixture of vectors
```
(cos(k theta), k sin(k theta)),   k=0,1,…,n/2 (even n)
                               or k=1/2,3/2,…,n/2 (odd n)
```
contains the origin. Each mixture weight splits equally between the two symmetric addresses, except for k=0.

Necessarily n≥L by the continuum double-zero bound. If L is even, L=2 ceil(π/theta), and a convolution of two minimal simple notches already attains it. For odd L, L+1=2 ceil(π/theta) is always available, so only n=L needs testing. The last vector has angle n theta/2 in [π,π+theta/2), hence negative horizontal coordinate and nonpositive vertical coordinate. Every other vector has angle in (0,π) and positive vertical coordinate. Among those with positive horizontal coordinate the smallest slope is rho=(1/2)tan(theta/2), attained by k=1/2, since k tan(k theta) increases until the first quadrant ends. Those with nonpositive horizontal coordinate are automatically strictly above the line of slope rho. If the slope of the final vector, (n/2)tan(n theta/2), is less than rho, the entire convex hull lies strictly above that line and cannot contain the origin.

Conversely, if the final slope is at least rho, its segment to the k=1/2 vector reaches the horizontal axis at x≥0. The previous vector (k=n/2−1) has angle between π−theta and π−theta/2, and therefore has negative horizontal and positive vertical coordinates (the odd case cannot occur at theta=π/2). Its segment to the final vector reaches the axis at x<0. Combining the two axis crossings gives a positive clock. At equality only the two outer vector types are needed.

## Five versus six steps

At theta=2π/5 the lower grid bound L=5 fails, since the final slope is zero; six steps are necessary. At theta=arccos(1/4) the length-five symmetric polynomial proportional to
```
1 + (5/4) z² + (5/4) z³ + z⁵
  = (1+z)(z²−z/2+1)²
```
meets the double-zero conditions. Five is then optimal. The two cases have the same rounded continuum bound, so the extra step is a true grid-phase obstruction, not a root multiplicity count alone.

This prices a single positive grid port at a named collision frequency. It does not optimize arbitrary mixed cubic frequencies, larger multiplicities, or imply Artin holomorphy.
