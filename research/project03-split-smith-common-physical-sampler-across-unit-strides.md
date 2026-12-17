# Identical split Smith factors need not share a physical sampler

The [sharp affine threshold](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7cc544be979ba5cf2607429611aff3f27ceaaee0/sources/project03-wild-jet-sharp-affine-stride-threshold.md) makes the ordered split Smith factors depend only on the valuation of the stride. Keep the **physical inverse labels** j in the columns binom(j/d,i), rather than changing their frame. At that exact threshold, different unit parts need not have a common minimizing label set, even though their full Smith profiles coincide.

Write P=p^s≤N<pP, m=floor(N/P), and d=P u. Let U be a set of allowed unit residues u mod p. At partial sum stage a there are a seeds and N+1−a physical columns. For a≥1 define the marked set
```
B_a(U) = {b in {1,…,m}: b ≡ u k (mod p) for some u in U, 1≤k<a}.
```
A common optimal physical column set for every stride with unit in U exists **exactly when |B_a(U)|≤a−1**. A common nested chain for all partial sums exists if and only if this condition holds at every stage. At s strictly above the affine threshold, all unit parts share the same physical optimization automatically.

For all p−1 unit classes at the threshold, there is a common full chain exactly when N<2P. At p=3,N=6 and strides 3 and 6, the stage a=2 asks for five columns from labels 1,…,6. Stride 3 disallows label 3 and stride 6 disallows label 6: the two lists cannot share an optimum of size five, despite identical Smith exponents.

## The exact shared-bank rule

After excluding physical label zero for a≥1, the common baseline weight of j is a·v_p(j). This remains the actual weight for j not divisible by P. For a high label j=P b with 1≤b≤m, the extra cost beyond the baseline is Σ_(k<a) v_p(b−u k); it is strictly positive (or infinite) precisely when b belongs to B_a({u}). The pair collision penalties do not depend on u. By the threshold exchange theorem the baseline minimum is attained for each individual unit. Hence a baseline-optimal set works for every unit exactly when it omits every b in B_a(U). There are only a−1 omitted positive physical labels, giving necessity.

For sufficiency, apply the threshold exchange to the pure stride d=P. Its compulsory positive seeds force the removal of the first min(m,a−1) high labels. The baseline objective is invariant under **arbitrary permutations of the m high labels**: each has valuation s, their mutual collision valuations are all s, and their collisions with any other label depend only on that other label. Thus permute an optimal set for d=P so its omitted labels include B_a(U).

For the simultaneous statement use the [nested physical sampler](https://github.com/eliottcassidy2000/absolute-shtuka/blob/41bd48f539c86641deb8ee804d07d33921c16f65/sources/project03-wild-jet-nested-physical-smith-sampler.md) for d=P. In reverse stage order its omitted high labels are exactly the first min(m,a−1) high labels until all have been omitted. Apply **one permutation** of high labels to the whole chain, ordering those labels by the first stage at which they enter B_a(U), smallest first. The sets B_a(U) increase with a. The size condition therefore guarantees every deadline under this order. Stage a=0 has all labels and imposes no restriction. For every unit class allowed, the permuted chain is optimal at every stage. This uses one common permutation, not a different rearrangement at each minor size.

For the universe of all units, B_2(U) already contains all m positive high labels, so m>1 is impossible. If m=1 all nonzero stages meet the size condition. Above the threshold no nonzero physical label is divisible by P, so the orientations of the unit labels stop affecting the objective entirely. This isolates a local obstruction to choosing **common minimizing labels**, not to numerical Smith equality, and not to arithmetic descent itself.
