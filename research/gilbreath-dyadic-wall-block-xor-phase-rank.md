# The shifted block-XOR wall has an exact phase-rank repair

The [actual prime wall through Pascal sampling](https://github.com/eliottcassidy2000/math/commit/f54436c9963e445f8d31c23729ca443e73ae140d) uses long runs of both prime colors. For an XOR over a full dyadic block of times, rather than a single terminal phase, the correct source is a tape of adjacent color *changes*, not colors. A fixed block alignment may miss every change, but **for every fixed column and every dyadic block length, the terminal-start alignment h=P−1 has a non-eventually-periodic block-XOR tape**, unconditionally for actual consecutive primes. The phase-mixing formula below describes exactly what survives.

## Formula and criterion

Let S denote the spatial forward shift on the prime mod-4 color word c. The parity at time t, column i, is b(t,i)=[(1+S)^(t+1)c]_i, using half-gaps before subtracting one. Normalized gaps differ only at time zero, harmless for eventual periodicity. For P a power of two, sum the P times from Pj+h through Pj+h+P−1, with 0≤h<P. In F₂[S],
```
sum_(u=0)^(P−1) (1+S)^u = S^(P−1).
```
Define the P column-seam tapes
```
a_r(k)= c_(i+Pk+P−1+r) + c_(i+Pk+P+r),     0≤r<P.
```
Then the shifted block-XOR word for time phase h is exactly the binary binomial transform of the tape
```
A_h(k) = XOR_(r submask h) a_r(k).
```
Indeed the block sum is (1+S)^(Pj+h+1) S^(P−1), and the factor (1+S)^(Pj) is (1+S^P)^j. The matrix of r submask h is lower triangular with unit diagonal, so these phase mixes are invertible. The binary binomial transform is an involution and preserves eventual periodicity in both directions: on formal power series it sends f(x) to (1+x)^(-1) f(x/(1+x)); rational series over a finite field are exactly eventually periodic coefficient tapes. The dimension of the span modulo eventually periodic tapes is therefore the same for the P time alignments and for the P seam tapes.

[Shiu's theorem](https://doi.org/10.1112/S0024610799007863) gives arbitrary long constant-color intervals of each color. Thus each a_r and every A_h has arbitrarily long zero runs. These runs occur arbitrarily far out, so such a tape is eventually periodic iff it is eventually zero. At h=P−1 every seam appears, so the XOR telescopes to c_(i+Pk+P−1)+c_(i+P(k+1)+P−1). This is the change tape of a single sampled color lane, which has arbitrarily long runs of both colors, and therefore infinitely many changes. This proves the specified alignment, also derived [independently](https://github.com/eliottcassidy2000/math/commit/150d9d15e24602883a883e05f39238290d7d0a10). Invertibility also identifies the quotient rank, rather than declaring the other alignments equally informative. In fact a particular time alignment is nonperiodic exactly when its explicit XOR of seam tapes is nonzero infinitely often.

## What this does and does not buy

For P=2 take any nonperiodic color tape z with arbitrarily long runs in both colors and set c_(2k)=z_k, c_(2k+1)=z_(k+1). The unshifted seam tape a_0(k)=c_(2k+1)+c_(2k+2) vanishes identically. The other seam a_1 is the change tape of z, and phase h=1 recovers its binomial transform. Thus an argument using only unbounded monochromatic runs cannot force the aligned XOR to live. The phase theorem supplies an actual-prime signal at every scale and in every fixed column, but does not assert that **all** phases live or that the underlying integer column is eventually binary.

The [mixed-wheel boundary graph](https://github.com/eliottcassidy2000/math/blob/2c13ea6a6d9cdfc55ba18d3a59496e265ea0f793/research/gilbreath-diamond-wheel-interval-boundary-graph.md) has a parallel register issue: changes invisible in one phase need not be invisible after a full marked comparison. Here the transfer is the specific invertible Pascal submask matrix, not just a connectivity analogy.