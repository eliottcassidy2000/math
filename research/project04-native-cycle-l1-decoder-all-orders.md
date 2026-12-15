# Full-radius L1 native Newton decoding at every circular order

The [prime-order L1 decoder](https://github.com/eliottcassidy2000/math/blob/477740ad6e3736421564c76badf58ab4a94a2c2c/research/project04-native-cycle-bank-optimal-l1-fault-decoder.md) works without any primality assumption for g>h≥4 and h even. The omitted composite-order input follows from [Vasilev's cycle-power edge-isoperimetric theorem, Theorem 1](https://smb.math.bas.bg/mem/index.php/memjournal/article/view/233).

Write h=2k and let U be the smaller shore of a pair-bank cut, with m=|U|. Its boundary is minimized at a consecutive m-vertex interval, since the graph is 2k-regular and consecutive intervals maximize induced edges. For m≤floor(g/2) and k<g/2 a consecutive interval has no wrapping edges; its exact cut is
```
|δ(U)| ≥ 2km−2Σ_(j=1)^k (m−j)_+
       = m(2k+1−m)     (m≤k),
         k(k+1)        (m≥k).
```
For m≥2 both expressions are ≥4k−2: in the first range the concave quadratic is minimized at an endpoint, and k(k+1)−(4k−2)=(k−1)(k−2). Equality is attained by adjacent pairs, so the uniform restricted bound is sharp.

For each observed depth threshold, minimize the sum of |x_i+x_j−y_ij| over x in [0,1]^g on all unerased pairs. The [existing coarea proof](https://github.com/eliottcassidy2000/math/blob/477740ad6e3736421564c76badf58ab4a94a2c2c/research/project04-native-cycle-bank-optimal-l1-fault-decoder.md) uses the restricted bound exactly once; all other cases need only the full-support distance and regular degree, which hold at these orders by the [distinct-circulant bank theorem](https://github.com/eliottcassidy2000/math/blob/fe9ffac2444b99e98c2ded5a7d87a1dddc32bf81/research/project04-native-distinct-circulant-pair-bank.md). Thus each LP uniquely decodes at 2e+s<h, and the complete histogram profile is recovered without identifying corrupted addresses. This replaces the preliminary periodic-support argument on this path. No claim about odd-degree matched banks is needed for the conclusion.
