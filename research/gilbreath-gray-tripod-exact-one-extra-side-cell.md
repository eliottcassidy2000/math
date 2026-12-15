# One offset per arm, plus an exact local obstruction to one fewer Gray repair cell

In the [matched Gray tripod repair](https://github.com/eliottcassidy2000/math/blob/d1837e78a52bd17d303d2f79b41fef63c04c204f/research/gilbreath-gray-tripod-literal-two-batch-repair.md), an arm class consists of left/right arms of length ℓ plus their common port edge. There are 2ℓ+1 suspects. The unrestricted parallel lower bound is ℓ+1. The source uses ℓ matched reads plus up to b more to distinguish the side. Here is a sharp criterion for adding **one** aligned comparison to the source's matched reads.

Contract the rest of the first graph. In the left fiber write v₀ for its hub and v₁,…,v_ℓ for its arm vertices; use the same fiber coordinates in the right copy. After subtracting the reference tape, a fault at position d on one arm toggles that arm's suffix v_d,…,v_ℓ. So for given d the two side candidates differ on both matched suffixes, and the ℓ matched comparisons already read their common d. One additional comparison distinguishes the sides for **every** d exactly if one endpoint belongs to the pair of ports at depth ℓ and the other lies **outside both arms** (including either hub). Necessity follows by first using d=ℓ, which requires exactly one port endpoint, then d=1, which requires that the other endpoint not lie on either arm. These two conditions are sufficient for all intervening d.

Consequently the ℓ+1 optimum is attained with this design iff an affected port has an aligned neighbor outside the union of the two marked arms. In the source's core prism Q_a with a≥3, this is always true: each core vertex has a cube direction other than the direction of the particular affected core edge. Flip that *other core bit* at the same port fiber coordinate. The result belongs to a third fiber, outside both arms. It is an actual aligned dyadic comparison, with no path XOR and no hidden extra reads. As a consequence the source's repair cost improves from ℓ+b to the exact ℓ+1 for every class, and the total explicit panel budget is
```
N+x+floor((2^b−1)/3)+2,
```
with the same parameters and asymptotic constants, but a bounded rather than logarithmic remainder. For every class this achieves the unrestricted lower bound ceil((2ℓ+1)/2). It does not optimize the allocation between first reads and core size over all aligned panels.

The model recovers the mod-four parity tape modulo global complement; it does not compare actual integer prime-gap heights.
