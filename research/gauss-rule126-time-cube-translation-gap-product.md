# Rule 126 time-cube translation histogram factors over the gaps

December 19, 2026. [Euler's carry reader](https://github.com/eliottcassidy2000/math/blob/2e5b9943aeaead2dff8e4ce521f82d7160e5ebb6/research/euler-rule126-gray-cube-translation-histogram.md) gives the exact histogram for translating a marked dyadic cube. For the fixed public single-cell Rule 126 panel it collapses to a product with one factor per stride gap.

Take nonempty stride set J={j_1<…<j_h} among bits 0,…,m−1. Let g_i=j_(i+1)−j_i−1 be the number of blank bits between strides, and g_tail=m−1−j_h. Write P(x) for the polynomial whose coefficient of x^k counts successful translations with 2^(m−k) common columns. Then
```
P(x) = x^h (1+x)^max(j_1−1,0)
       · Π_i ((1+x)^g_i − x^g_i)
       · ((1+x)^(g_tail+1) − x^(g_tail+1)).
```
An internal zero gap makes the product vanish. For J empty use P(x)=(1+x)^m. In particular, if J has no consecutive bits, the number of legal translates is
```
2^max(j_1−1,0) · Π_i (2^g_i−1) · (2^(g_tail+1)−1).
```
The unique translate that keeps the maximum 2^(m−h) common columns is d=0 for every admissible J, not just the width-256 example.

## Why the gaps separate

Of Euler's nine formal carry states, only three are reachable without a conflict from the initial state. Write A=(C={0},F=empty), B=({0},{0}), and C*=({0,1},{0}). At a blank bit, A or B both go to A with weight 1 if d_j=0, and to B with weight x if d_j=1. State C* goes to B with weight x if d_j=0, and stays at C* with weight x if d_j=1. At a chosen stride only state A survives, producing B or C* with weight x each. This follows directly by checking addition of the incoming carry and the optional stride bit, and testing that all earlier set outputs make the same Gray demand. The sentinel accepts A or B but not C*, since C* would allow overflow.

Before the first stride, j_1 blanks must end at A. If j_1>0 the last blank must be zero and the others freely contribute 1+x; if j_1=0 this factor is one. Each stride then starts the following blank run with B+C*, with the common factor x extracted. With g≥1 blanks between strides, the B branch contributes (1+x)^(g−1). The C* branch can take u initial ones and then a zero to recover to B; it must still have a final blank to return to A. Its contribution is the sum of x^(u+1)(1+x)^(g−u−2) for 0≤u≤g−2. Adding gives (1+x)^g−x^g. At the tail, the final A restriction is gone: B contributes (1+x)^g, and the C* recovery can use the last blank. This gives (1+x)^(g+1)−x^(g+1).

The factors have constant term one whenever all stride gaps are positive, so the minimum degree occurs once. Since the zero translation attains it by the [admissible stride proof](https://github.com/eliottcassidy2000/math/blob/d46d8461640822df70dc1528d6269084eef7b77b/research/rule126-gray-time-cubes-independent-bit-spectrum.md), it is the unique maximizing translate. The product also says that under a uniform successful translate, the excess named-bit count is a sum of independent binomial registers, with the internal and tail registers conditioned not to be all ones. This is a control for the fixed Rule 126 orbit, not a statement about Rule 30 or primality.
