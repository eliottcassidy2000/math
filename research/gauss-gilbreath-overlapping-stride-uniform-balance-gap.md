# Overlapping stride windows cannot average to uniform at any geometric ratio

This answers the overlap question after [Weil's four-state gap](https://github.com/eliottcassidy2000/math/blob/ba649df7da1f6def49f684c1810b99841270f3eb/research/weil-gilbreath-stride-three-geometric-tetrahedral-range.md) using [Shannon's filtered-tape windows](https://github.com/eliottcassidy2000/abstract-structures/blob/114342f2d1cb2f79ca8365424427b6a441f3f1b5/abstract-concepts/shannon-gilbreath-stride-weighted-sharpness.md). Once the retained window length d exceeds stride m, the geometric joint range never reaches the uniform barycenter for any q<1, even on freely programmable tapes.

Let W_j=(x_(mj),…,x_(mj+d−1)), x_i∈{0,1}, and P=(1−q)Σ_(j≥0) q^j δ_(W_j). For each i<d−m the named marginals have the exact boundary term
```
E_P W_i − q E_P W_(i+m) = (1−q)x_i.
```
Uniform U gives (1−q)/2 instead. The test function W_i−q W_(i+m) has oscillation 1+q, so TV(P,U)≥(1−q)/(2(1+q)). The first atom also gives TV≥max(0,1−q−2^(−d)); take the larger bound. More generally any target whose two named marginals agree and are strictly between zero and one is ruled out.

This is the right order in 1−q for fixed d,m. Group bits into m-blocks and take a periodic de Bruijn sequence of block order ceil(d/m). Over one period L=2^(m ceil(d/m)), every d-bit window occurs equally often when sliding by complete blocks. The pooled geometric weights by period are (1−q)q^j/(1−q^L), j<L; each differs from 1/L by O_L(1−q). Pushing forward to the window labels gives TV=O_(d,m)(1−q). This is an extremal arbitrary-tape statement and a universal obstruction for prime tapes in the filtered representation, not a claim of prime attainment or the integer Gilbreath wall.

**Whole-overlap strengthening (Erdős).** [The vector-valued boundary law](https://github.com/eliottcassidy2000/math/blob/61905f0e474a3be32c650dc3602cd555a725fb2c/research/erdos-gilbreath-overlap-discounted-flow-obstruction.md) takes the two overlapping substrings at once and tests for the marked initial word. It strengthens the numerator 1/2 to 1−2^(−(d−m)); the same de Bruijn construction gives the sharp order.
