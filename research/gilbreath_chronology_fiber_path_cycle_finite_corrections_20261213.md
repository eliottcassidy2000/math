# Finite corrections behind the chronology Poisson cubes

The [random chronology cube result](https://github.com/eliottcassidy2000/math/blob/a1ca9b9ea551da0f7cf466b6f07c984f2176cc42/research/gilbreath_sparse_chronology_fibers_poisson_cubes_20261213.md) gives n!/e fibers for both path and abstract cycle allowed-swap graphs. The finite corrections distinguish the two clocks.

**Theorem.** Let F(P_n) and F(C_n) count the marked chronology fibers for the allowed path and allowed cycle on n labeled heights, respectively. Then
```
e F(P_n)/n! = 1 − 1/(2n²) + O(n⁻³),
e F(C_n)/n! = 1 − 1/n − 3/(2n²) + O(n⁻³).
```
For the path, the probability a random order has singleton fiber is e⁻² + O(n⁻²): its order-1/n correction also cancels. More generally if J is the number of path edges occurring adjacently in a uniform order, then for any fixed real s,
```
E[(1+s)^J] = e^(2s) [1 − (2s²+2s)/n] + O_s(n⁻²).
```
These statements price the finite combinatorial carriers, not an ordering of a prime tape.

## Fiber count

The frozen nonedges form the conflict graph. Its acyclic orientations count fibers by chromatic evaluation at −1. Equivalently count graph colorings by first choosing the matching of equal-color pairs: because the allowed graph has no triangles (n≥4), each color class is a singleton or an allowed pair. A matching of k pairs gives the falling factorial (q)_(n−k) when q colors are available; evaluation gives the signed contribution (−1)^k(n−k)! to the orientation count. The path and cycle have matchings C(n−k,k) and [n/(n−k)] C(n−k,k). Divide by n! and use
```
R_n(k) = k! C(n−k,k)/(n)_k
       = product_{i=0}^{k−1} (1 − k/(n−i))
       = 1 − k²/n + k²(k−1)²/(2n²) + O(poly(k)/n³)
```
uniformly for k≤n^(1/10). The large k factorial tail is smaller than any fixed inverse power. This expansion follows from two terms of log(1−k/(n−i)), then exponentiating; the remainder is bounded by a fixed polynomial in k on the stated range. In the cycle multiply by 1+k/n+k²/n²+O(k³/n³). Summation against (−1)^k/k! gives e⁻¹ times the signed Poisson moments of parameter −1: the first through fourth normalized moments are −1,0,1,1. Hence the path has no order-1/n term and the cycle has coefficient −1; the second-order terms are −1/2 and −3/2.

## Path singleton and generating function

Expand (1+s)^J via edge subsets. For a subset of k edges of the path with q contiguous runs, the required adjacencies can be fused into q reversible blocks, giving probability 2^q/(n)_k. The number of such subsets is C(k−1,q−1) C(n−k,q), by composing the used edges into runs and placing them in the path. For q=k this is the matching contribution, giving e^(2s)[1−(4s²+2s)/n]. For q=k−1, k≥2, the leading term contributes 2s²e^(2s)/n. Terms q≤k−2 contribute O_s(n⁻²): writing q=k−j, each is bounded for k≤n^(1/10) by (2|s|)^k/k! times O((Ck²/n)^j); the full large-k tail is bounded by (2|s|)^k/k!. Adding gives the formula. A singleton order is exactly J=0, so the cancellation at s=−1 is a finite counterpart of the different order-weighted and mark-weighted Poisson rates.

The path values at n=10,20,50,100,300 give n²(eF/n!−1) approximately −.66226, −.56756, −.52466, −.51199, −.50392, independently checked by the finite matching sum. This extends the [conflict graph census](https://github.com/eliottcassidy2000/abstract-structures/commit/3dbed66542bce240ed18f115a4244aa925852f35), without positing a Rule 30 or prime realization of the abstract cycle.
