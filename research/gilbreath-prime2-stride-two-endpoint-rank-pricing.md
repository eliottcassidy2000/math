# The physical stride-two ribbon prices endpoints by their high degree

Combine the [global ternary register](https://github.com/eliottcassidy2000/math/blob/92b05f015092decf8ee19f0b67734b6b5c2bfcdf/research/gilbreath-prime2-global-ternary-carry-register.md) with [dyadic seam merging](https://github.com/eliottcassidy2000/math/blob/d784bc7a2fd4a0a6f7964d08508cb0affc874410/research/gilbreath-prime2-dyadic-straight-gaps-merge-turn-packet-endpoints.md). The physical pure ribbon in the [prime anchor](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-two-selector-8192-physical-collar-mass.md) has row stride 2P. Thus a surviving endpoint of degree D costs at most **one** exceptional rank when floor(D/P) is odd, rather than two. Equal exceptional row labels can be counted just once even when they come from different clusters.

Write every unmerged or merged endpoint in the unreflected coordinate as A_D(x+c) using the reciprocity in the seam-merging proof. In the shared-carry formula set j=floor(D/P), h=2q+h0 where h0 is fixed for that endpoint, and write h0=2s+ε with ε=0 or 1. Its two exceptional row functions are binom(h,j), binom(h,j−1), reduced modulo two. By Lucas:
```
j=2t+1:  ε binom(q+s,t), binom(q+s,t)
j=2t:    binom(q+s,t), ε binom(q+s,t−1)
```
A negative lower index is zero; generalized binomials make this valid even when s is negative. The shared ternary remainder still costs only two in total.

After the same projection by k=2048 differences down the physical ribbon, each surviving row label (s,t) becomes binom(q+s,t−2048), by the finite-difference identity. Drop labels whose second coordinate is below 2048 and deduplicate identical remaining labels across all endpoints. If U is the number of remaining distinct labels, then the rank of the full free-cluster contribution is at most **2+U**. This only uses an upper bound on the rank of these labels; it does not assume they are linearly independent.

In the anchored collar the free contribution must supply at least 3935 rank. Therefore **U≥3933**. In particular if J of the C+B endpoints surviving the dyadic merges have odd high degree, then
```
2(C+B)−J ≥ 3933.
```
Thus the earlier C+B≥1967 is only the unmarked floor. If all surviving high degrees are odd, C+B must be at least 3933, even before any label coincidences. The conclusion is conditional on the same prime anchor and finite gap cap as the original tariff. It does not assert which high-degree parities a true failing route would encounter.
