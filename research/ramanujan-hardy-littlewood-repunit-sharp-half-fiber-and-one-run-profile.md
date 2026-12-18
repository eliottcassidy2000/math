# A sharp half-fiber bound for every nonzero two-block binary residue

Let q=2^L−1, L≥2, and 0<a<q. For two independent L-bit slots, let N_W(a) count ordered pairs with total Hamming weight W and sum a modulo q. The [cyclic reset model](https://github.com/eliottcassidy2000/math/blob/f203c4cd3cb7d67c06cb23e6ae8cbbf821a9c63d/research/hardy-binary-repunit-carry-resets-run-anticoncentration.md) gives the exact global bound
     
    N_W(a) ≤ 2^(L−1).
     
Equality is possible **only** at a support endpoint: either wt(a)=1 and W=L+1, or wt(a)=L−1 and W=L−1. (For L=2 both cases occur.) The excluded zero residue has different counts and no such bound.

## A two-site conditional certificate

The source's model chooses independently at each bit to keep the incoming carry or reset it to the opposite of the residue bit. A mask with a reset determines a unique cyclic path; the all-keep mask has two constant paths. For all these paths W=wt(a)+number of ones among the next-carry states.

Pick any consecutive cyclic residue bits that differ, so the two associated reset targets differ; call them A,B. Freeze every keep/reset choice outside these two positions. If at least one frozen position is a reset, the incoming state to the two-site block is fixed by the last such reset, and the block's outgoing choice can affect only the continuation up to the next frozen reset. If incoming state is A, the first choice is irrelevant, and the second choice gives two distinct weights, twice each. If incoming state is B, keeping at the first position gives two copies of the unchanged path. Resetting there and keeping at the second changes some same-sign consecutive contribution of length at least two, whereas resetting twice changes just the first position. This gives two further distinct weights, one copy each. Hence every requested weight costs at most two of the four choices, for all 2^(L−2) frozen masks.

When all frozen positions keep, each of the constant paths occurs twice (all-keep and one appropriate reset), and the two-reset path has an interior weight and occurs just once. This exceptional frozen mask obeys the same bound, and rules out equality for an interior weight. The constant-0 endpoint W=wt(a) permits arbitrary resets at the wt(a) sites targeted to 0, and no other resets, so it has count 2^wt(a). Similarly the constant-1 endpoint W=L+wt(a) has count 2^(L−wt(a)). These give exactly the stated equality cases. Compare the older [support theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/088faee47dfaab747488aa81f6d72ba9436bbcc3/abstract-concepts/repunit-carry-poset-exact-digit-sum-spectrum.md): endpoint reachability there does not give these multiplicities.

## Exact interior profile for one run

Suppose the residue has one cyclic zero-run of length u and one one-run of length v, u+v=L. For an interior weight write Δ=W−L, so −u<Δ<v. Set h=min(u+min(0,Δ),v−max(0,Δ)). Then
     
    N_W(a)=2^(L−|Δ|)(1−4^(−h))/3.
     
Every interior mask resets somewhere in each run: otherwise the carry is constant and has an endpoint weight. Let g_0 and g_1 be the numbers of initial keep decisions in the zero- and one-run respectively. The path weight discrepancy from L is g_1−g_0. On each run the first reset must occur strictly within its length, and the count of masks for given g_0,g_1 is 2^(L−g_0−g_1−2). The allowed pair with the smaller waiting time k has k=0,…,h−1, giving the geometric sum. In particular the central one-run maximum over u+v=L is floor(2^L/3), attained exactly at the most balanced run lengths. This argument does not claim the central maximum over multiple runs, although direct enumeration through L=14 finds no larger central count among them.

More generally for r cyclic one-runs, the long-run coupling works for **every** Δ, not just zero: the profile normalized by 2^L differs uniformly by at most Σ 2^(−ℓ_i)+2^−L from the probability mass function of the difference of two independent sums of r Geometric(1/2) variables supported on nonnegative integers. The event that all finite runs reset converts each initial waiting time into the corresponding untruncated variable, and the union bound plus the single extra all-keep path gives the error.

Direct enumeration of both L-bit slots verified the half-fiber bound, its equality cases, and the one-run formula on 17,212 nonzero residue/weight cells for 2≤L≤9. Related cyclic addition questions are studied in [Spiegelhofer–Wallner](https://arxiv.org/abs/1707.07945); none of their estimates is needed for the two-site proof. These are integer counts, not the prime-weighted Hardy–Littlewood pool.

AI-assisted research.
