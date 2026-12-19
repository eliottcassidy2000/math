# Biased ceiling cooling at every fixed offset from a lacunary depth

Extend the [biased endpoint-run limit](https://github.com/eliottcassidy2000/abstract-structures/blob/e89dccc8cd4bf71ee2dbe34d9f412c6646e1ca92/abstract-concepts/gilbreath-ceiling-cooling-geometric-endpoint-runs.md) for the iid absolute-difference model. Write q for the probability of an endpoint, and p for the conditional probability of the top endpoint. Fix integers u≥1 and v≥0. For t_k=2^k u+v, n_k q^(t_k+1)→s>0, put

    b=(1−(1−2p)^(2^popcount(u)))/2.

Let Z_(v,j)(b) be the probability that j successive outputs of the depth-v binary difference on j+v iid Bernoulli(b) bits all vanish. Then the probability that the original tape has no top endpoint at depth t_k tends to

    exp(−(1−q)s (1−(1−q) Σ_(j≥1) q^(j−1) Z_(v,j)(b))).

In particular, the high part u matters only through popcount(u). The low offset v determines a fixed binary filter on the effective input. This is an iid control, not a law for prime gaps.

## Why the masks separate

For k large, the bits in u<<k and v do not overlap. By the binary Pascal submask identity, the depth-t_k output at position i reads the endpoint bits at offsets

    i + 2^k a + c,    a ⊆ u, c ⊆ v,

where ⊆ denotes the bit-submask relation. Condition on a full endpoint run of length t_k+j with j fixed. For x=0,…,j+v−1, define the effective bit Y_x as the XOR of the labels at x+2^k a for a⊆u. These sets are pairwise disjoint once j+v≤2^k, and their maximum address fits in the run, so the Y_x are exactly iid Bernoulli(b). The j original outputs are precisely the depth-v binary differences of Y. This is equality in distribution for the finite run, before taking limits. Conditional on a run reaching t_k+1, its output count has geometric law (1−q)q^(j−1). Truncate that geometric tail, apply the exact finite identity, and use the same complete-run renewal sandwich as in the predecessor study.

For v=0 the safe probability given j is (1−b)^j, giving hot-run constant b/(1−q(1−b)), as expected at u=1. For v=1 the effective bits must all be equal. Now the hot-run constant is
```
1 − (1−q) [ b²/(1−qb) + (1−b)²/(1−q(1−b)) ].
```
At p≠1/2 it exceeds the v=0 constant for fixed u. In fact, with a=1−b, the increase equals (1−q)b(a−b)/[(1−qa)(1−qb)]>0. At p=1/2 all finite filters again produce independent fair outputs, and the original uniform-run law is recovered.

For general fixed v the sum also has a finite matrix form. Use the previous v bits as the state, weight appending 0 or 1 by 1−b or b, and keep just transitions for which the depth-v Pascal read is zero. Calling this substochastic matrix T and the initial product row distribution π, the safe-run probability averaged over the geometric output count is (1−q)πT(I−qT)^{-1}1. This permits exact rational evaluation for rational p and q, regardless of how large the actual depth 2^k u+v becomes.
