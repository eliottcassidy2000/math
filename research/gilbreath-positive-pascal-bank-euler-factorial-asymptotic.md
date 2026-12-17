# The unrestricted optimal Pascal bank has a factorial correction with exponent 1/e

The [all-order optimum](https://github.com/eliottcassidy2000/math/blob/64fea4164bc164bf4ad4871f1412cf637cd9c8f2/research/gilbreath-positive-pascal-banks-uniform-all-order-proof.md) defines a common prefix X_j for the banks of large enough maximum signed order. As j grows this increasing-order prefix satisfies
```
X_(r+1)/X_r = r − 1/e + O(1/r),
X_r = C (r−1)! r^(−1/e) (1+O(1/r))
```
for some finite positive C. This is a different limit from Euler's fixed-maximum-order exponential growth, where the maximum order is held fixed while the prefix length grows.

For j≥3 the proved lower growth is X_j/X_(j−1)≥j−2. The alternating envelope B_(j−1)≤1 gives the upper growth X_j/X_(j−1)≤j, as X_(j−1)≥1. For k=2,…,floor(r/2), the product of those bounds gives
```
1/k! ≤ binom(r,k) X_(r−k)/X_r
     ≤ (1/k!) · r(r−1)/[(r−k)(r−k−1)].
```
The extra factor is 1+O(k/r) uniformly in this half range. Therefore replacing the first half of the normalized alternating sum by reciprocal factorials costs O(1/r), because Σ k/k! converges. The tail in k is bounded by its first magnitude by the increasing-magnitude property in the opposite, site index from the all-order proof. That first magnitude is O(1/floor(r/2)!), by the same product bound extended by one term. The factorial series tail has the same negligible size. Hence B_r/X_r=Σ_(k≥2)(−1)^(k+1)/k!+O(1/r)=−1/e+O(1/r). The discarded constant 1/X_r is O(1/r) by growth or strict increase.

Finally, subtract log r from log(X_(r+1)/X_r). The remainder is −1/(er)+O(1/r²). Its sum after adding back 1/(er) converges absolutely with tail O(1/r); harmonic sum minus log r converges with that same rate. Exponentiating proves the stated form and strict positivity of C. The occurrence of 1/e comes from the alternating Pascal coefficients at distance at least two from the endpoint, after the factorial rescaling.
