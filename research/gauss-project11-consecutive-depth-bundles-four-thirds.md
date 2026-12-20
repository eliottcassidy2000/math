# Consecutive binary reads can approach a 4/3 common-potential cost ratio

The sharp two-level binary cost ratio is 8/7. This is **not** uniform in the number of consecutive read levels, even on internally disjoint parallel paths over a fixed binary residue field. At depth 2s, s≥2, a simple bundle of at most 2s+1 paths attains a ratio at least 4/3−4/(3s). The same construction works over every fixed finite residue field.

Use the [two-terminal weighted trie formula](gauss-project11-theta-sharp-mixed-depth-ratio.md). Take the total mass to be 3. One path of weight 1 is on its own first-level branch. Put mass 2 on another branch, all sharing the first s digits. After those s digits, fork this heavy bank evenly in every residue direction for k=ceil(log_F s) levels, where F is the residue field size. Stop forking after k levels. Take one path for each leaf of the heavy bank, with weight 2/F^k. (For a simple graph use paths of length two and put the same price on both edges.) Here k≤s and the number of paths is F^k+1≤Fs+1. Integer prices follow by scaling.

The independently optimized matched mass is 2 in each of the first s layers and 1 in every later layer: at the very first fork the heavy bank's largest child already has mass at most 1. This gives independent cost 3s. The light path scores 2s matched weight across all layers. Every heavy path scores the same, namely
```
2s + 2 R,  where R = ∑_(j=1)^s F^(−min(j,k)).
```
Thus the exact common cost is 4s−2R, and the ratio is 4/3−2R/(3s). Since R≤1/(F−1)+s/F^k≤2, the claim follows. In particular this example counts *every* individual digit level, with no omission of the intermediate levels during which the heavy bank fragments.

This leaves a genuine sharpness question between 4/3 (asymptotic lower bound) and [the majority upper bound 2](euler-selector-depth-two-all-parallel-paths.md). It is a finite selector-model calculation, not a descent result.
