# Exact step price for fractional progression packs in consecutive windows

This extends [Hadamard's arbitrary-step transfer](https://github.com/eliottcassidy2000/math/blob/566ee99457f0d0cba084cbcc104f2f28ad435531/research/erdos935-step-uniform-singleton-fractional-packing.md) and keeps the [named singleton-loss register](https://github.com/eliottcassidy2000/math/blob/255f55c1f6f8e34decbd591d5c89f860bcf71bd8/research/erdos935-exact-triple-singleton-merge-loss.md). The combinatorial optimum below is unconditional. Its number-theoretic transfer uses the announced height inequality as a premise and does not prove Erdős #935(i).

For a k-site consecutive block indexed 0,…,k−1, weight each internal three-term arithmetic progression T by w_T≥0, with site loads at most one. Let ν=Σw_T and let L=Σw_T log h_T, where h_T is the positive common difference. Write k=3m+r, 0≤r≤2. For k≥6 the full feasible mass range is [0,k/3], and the **exact minimum loss at any prescribed mass** is
```
L_min(ν)=max(0,ν−m) log 3.
```
It follows that below the endpoint the optimum can be obtained without any step greater than three; at the endpoint the total step-three mass is just r/3, independent of k.

**Lower bound.** A progression with step not divisible by three visits each residue mod 3 exactly once. Its total packing mass is therefore at most the cardinality m of a smallest residue class. At least ν−m mass must lie on steps divisible by 3, every such step costing at least log 3. This also works for any finite offset set with m replaced by the smallest mod-three class, though attainment then need not hold.

**Attainment.** Disjoint consecutive triples give mass m at zero loss. For k=7, the weights on consecutive triples (ordered by starting offset) are (2,1,0,1,2)/3; add (0,3,6) with weight 1/3. For k=8 the consecutive weights are (2,0,1,1,0,2)/3; add (0,3,6) and (1,4,7), each with weight 1/3. Each site then has load exactly one. Append as many disjoint consecutive triples as needed. Widths divisible by three are tiled outright. Scaling and interpolating these constructions gives the stated budget for every mass. The marked residue capacities are the invariant; the remote narrow transfer is the atlas distinction between [coherence and cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md).

## Consequence for the announced singleton bounds

Assume the quoted preprint bounds for triples: at step one use P(T)≥n^χ/C₁ with C₁=2345, and at step three use P(T)≥n^χ/C₃ for an absolute constant C₃ (the arbitrary-step statement supplies one), where n is the block start. Let Q₂ be the powerful part of the full block product M. The saturated weights give
```
Q₂(M)/M ≤ B_k C₁^(k/3) (C₃/C₁)^(r/3) n^(−χk/3),
B_k = 2^(k/12+O(1)) ∏_{3≤p<k} p^(c_p−floor(c_p/p)),
c_p=ceil(k/p).
```
The O(1) in the 2-exponent may be replaced by an absolute upper constant. To see the correction explicitly, each odd simple prime contribution in a selected triple consumes load at a unique valuation-one site. For each odd p<k the number of such sites is at most c_p−floor(c_p/p), by counting the forced squares on the p-multiple rail. If p≥k it can divide only one block site, so the weighted contribution is already bounded by the actual singleton factor and incurs no loss. At 2 every selected step is odd; a triple contributes a singleton only if its middle site is 2 mod 4. Outside the initial seven- or eight-site patch, the chosen middle sites are spaced by three, and at most one in four contributes. The initial patch has bounded total mass. This preserves the corrected two-adic leading constant of the disjoint-triple method while removing the lost exponent from the final one or two sites. The cost of the nonunit steps is bounded independently of k.

This is a best possible **step penalty** for this unweighted packing formalism, not an optimal small-prime correction or a best possible inequality for actual integers.