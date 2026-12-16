# A quantitative gain over the half-primorial bound near linear tower height

The [balanced-window theorem](https://github.com/eliottcassidy2000/math/blob/ce418bee630889b65cd9da9d06321897d5f02a03/research/gilbreath-power-four-balanced-quarter-window-certificates.md) moves above exponent 1/2 for every fixed tower power β>1. Its proof also gives a shrinking gain when β itself tends to 1. Put B=log log n, C=log log log n. Fix any c>0 and any constant A>3/(2c). If
    log Q ≥ log n (1+A C/B),
then for all sufficiently large n in the same common-start wheel model,
    log g_min ≥ n/2 + n/[8(log n)^c].
As before this is a forced-prime lower bound, not a construction of an admissible center.

**Proof.** Cut off at a power-four height Q' whose logarithm is log n (1+A C/B)+O(1), and let L=2 floor(c B/log 4). Every carry window of length L is balanced at arc width δ=1/4+ε with ε=1/[2(log n)^c], since ε≤(1/2)4^(-floor(L/2)). The balanced-window proof counts only O(L³) words of length L. Partition into nonoverlapping L-windows and an arbitrary tail, of length below L. For a full word of length k'−1=log_4 Q', the number of candidate intervals is at most
    2^L (K L³)^(log_4 Q'/L),
with fixed K; each interval has length O(1/Q') by the last affine iterate. The log of the count is at most
    (3/(2c)+o(1)) (C/B) log n.
Each interval contains O(1+n²/Q') distinct reduced fractions of denominator at most n. Therefore the exceptional prime grids together have cardinality at most
    n exp(−(A−3/(2c)+o(1))(C/B)log n)
and total log mass o(n/(log n)^c). This uniform estimate does not count separate prime lattices as independent. A nonzero grid point has one reduced prime denominator.

For p≤n(1/2+ε/2), the limiting available span is at most 3/4−1/(4(1/2+ε/2))≤1/4+ε/2. The O(1/p) displacement correction is harmless for p comparable to n; the lower fixed fraction is already forced for all but the same negligible exceptional set, using a smaller arc or the vanishing of the available interval. Thus every other prime up to this cutoff must divide the center. The classical [prime number theorem error estimate](https://math.colgate.edu/~integers/s61/s61.pdf#page=5), θ(x)=x+O(x exp(−a√log x)), is o(n/(log n)^c) here. It leaves a gain (1/4+o(1))n/(log n)^c; we state the weaker constant 1/8. For other lengths, sandwich between adjacent multiples of four.

This detects a vanishing excess over one half, even for some Q=n^(1+o(1)). It does not establish a gain for every Q/n→∞, nor a sharp coefficient in this intermediate regime.
