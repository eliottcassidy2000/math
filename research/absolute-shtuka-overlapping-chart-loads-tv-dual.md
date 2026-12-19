# Overlapping chart loads: the exact TV dual and a two-layer example

The [sparse deletion theorem](https://github.com/eliottcassidy2000/math/blob/5151312dc3842b7b301e1743f74b6dece2c56518/research/absolute-shtuka-sparse-proper-chart-hypergeometric-tv.md) decouples target layers whose separation exceeds the number b of deleted marks. Without that separation, keep each complete column of the hypergeometric deletion matrix H. An exact dual, with no separation assumption, is
```
minimum worst-chart TV = max_(0≤w_j≤1) [Σ_j p_j w_j − max_K Σ_j H_(j,K) w_j].
```
Here n is the global number of marks, m=n−b, H_(j,K)=C(K,j)C(n−K,m−j)/C(n,m), and p is the prescribed chart load law. A maximizer can set all weights outside supp p to zero. This follows by symmetrizing as in the sparse theorem, writing TV(p,Hq)=max_(0≤w≤1) w·(p−Hq), then applying finite linear-programming duality to the simplex of global load mixtures q. Optimizers give physical certificates: q constructs an exchangeable global law, and w proves no law is closer. Overlapping target rows do not permit independent knapsack allocation.

## Exact one-deletion curve for two central adjacent loads

Let n=2h, m=2h−1 and prescribe weights p,1−p on the neighboring loads h−1,h. Then
```
minimum worst-chart TV = (h−1)/h · |p−1/2|.
```
For p≥1/2, take global load h with probability 2(1−p) and load h−1 with probability 2p−1. Load h deletes to the two layers equally. Load h−1 contributes only to the lower target layer, with efficiency λ=(h+1)/(2h). Thus the upper layer is matched exactly and the missing lower-layer mass is (2p−1)(1−λ).

For the matching dual, weight the lower layer 1, upper layer 1/h, and all others zero. The only global columns touching either are h−1, h, and h+1. Their weighted deliveries are λ, (1+1/h)/2=λ, and λ/h respectively. The dual value is p+(1−p)/h−λ=(h−1)(p−1/2)/h, as claimed. Reflection covers p≤1/2. This also works when h=1.

At p=1/2 the joint law exists exactly even though neither single-layer point mass extends for h>1: one shared column glues both layers, a possibility absent in the sparse setting. The result is a finite numerical coupling statement, not a common-basis or Frobenius splitting theorem.
