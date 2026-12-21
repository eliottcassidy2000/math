# A classical seven-of-fourteen halving gives two Boolean layers, but not the quintic

Continue the [shifted-face quintic sieve](https://github.com/eliottcassidy2000/math/blob/24dd7ac333f4a25b9fedf2c0fed39de349c4f9c2/research/littlewood-shifted-two-adic-face-higher-boolean-gauge-cutoffs.md) and the [odd-slab sign spectrum](https://github.com/eliottcassidy2000/math/blob/3eb1770048a2d7a1d53e8404e59016d922e8575a/research/shannon-odd-hypersimplex-gauge-coordinate-eigenspace-rigidity.md).

## Actual witnesses at half-weight seven

Kreher and Radziszowski [constructed a halving of the 7-subsets of 14 names into two 6-(14,7,4) designs](https://www.cs.rit.edu/~spr/PUBL/paper8.pdf). This is an existence result with an explicit construction, not merely a feasible parameter record. Put f=+1 on one half, −1 on the other. Every fixed six-set is contained in four blocks of each sign, so its correlation with f is zero. Indicators of smaller sets are rational combinations of six-containment indicators by double counting. Consequently f is a Boolean vector in **pure Johnson layer 7**. Complement acts by (−1)^j on layer j, so this is an odd slab gauge, with opposite signs on complementary seven-sets.

There is also an explicit way to obtain a Boolean sign in **pure layer 6** on the same 7-of-14 slice: multiply this f by the spin z_i=2x_i−1 of any single named coordinate. More generally, on an m-of-2m slice a pure top-layer sign f gives z_i f in layer m−1. Indeed its inner product with a test polynomial of degree ≤m−2 vanishes since multiplying the test by z_i raises degree by at most one. Its complement parity is now (−1)^(m−1), so no layer m remains. The layer-6 witness here is complement-even and is not an odd gauge for the odd-slab kernels.

## The two sign observers at the top

Using the parity convention s(A,B)=(−1)^|A∩B| for distinct opposition pairs, the established formula gives the switched row sum 1+(-2)^m/2 on the top layer for odd m. For the geometric majority kernel s(A,B)=sign(2|A∩B|−m), the corresponding row sum is
```
(-1)^((m−1)/2) binom(m−1,(m−1)/2) − 1.
```
For a direct calculation take the test ∏_(j=1)^m (x_(a_j)−x_(b_j)) on m disjoint coordinate pairs, and evaluate at the point containing all a_j. This is a top-layer harmonic test: a containment monomial of degree <m misses some pair and cancels under its exchange. The full geometric sign sum only sees choices of one endpoint per pair, giving Σ_w (−1)^w binom(m,w) sign(m−2w). Pair the terms at w and m−w, divide by two to pass to opposition pairs, and subtract the diagonal. The ordinary alternating-binomial identity yields the displayed value. Each sign operator is scalar on the layer by the Johnson scheme. At m=7 this gives **−63 in the parity register and −21 in the geometric one**. In both cases switching by f gives that common signed row sum; it does not claim the switch is a coordinate gauge or is optimal.

## Why the next multiplication does not produce degree five

Multiplying f by two distinct spins preserves Boolean values and oddness, and has no component below layer m−2, but it cannot land purely in layer m−2: its correlation with the original f is E(z_i z_j)=−1/(2m−1), which is nonzero.

More strongly at m=7 and m=15, **no Boolean multiplier of degree at most two** can take a Boolean top-layer f to a pure layer m−2 Boolean sign. If both layers are pure, their product g is complement-even. Orthogonality of the two means E(g)=E(f·fg)=0, making a degree-≤2 multiplier pure quadratic. But the [prime-power normalized-face obstruction](https://github.com/eliottcassidy2000/math/blob/a20d1a364178533b22f3386fd99b1621bd5a346b/research/shannon-normalized-face-prime-power-divisor-gauge-obstruction.md) excludes pure quadratic Boolean signs in both cases, using 7 and 5 respectively. This is a route obstruction, not a degree-five exclusion. The degree-five existence question at both remaining odd half-weights is unchanged.
