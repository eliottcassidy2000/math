# Four-word checksum sectors: the next exact pair-agreement band

**Proved.** Extend the [mixed Hamming reduction](https://github.com/eliottcassidy2000/math/blob/dab175e4f12c7fbfec55ba90e797dcbba8d3eb45/research/erdos-1440-almost-full-window-erasure-exact-prefix-law.md) and the [two-intact-window cutoff](https://github.com/eliottcassidy2000/math/blob/31d884a6c4328bb468648f49e1602d59e4a3c951/research/hadamard-gilbreath-two-intact-windows-triplet-cutoff.md). Write h for the number of windows guaranteed intact, m for total windows, B for binary coordinates in one component pattern, and ℓ=h−1. A same-checksum class may have at most ℓ pairwise agreements. The remaining m−B coordinates are ternary.

In the band
```
5ℓ < m+B ≤ 6ℓ,     B≥2,
```
the exact largest class has four words, and the entire sector can be partitioned into such classes. Thus its optimal class-size vector is uniformly four, requiring exactly 2^B 3^(m−B)/4 checksum labels. This extends the earlier large-m triplet cutoff to a different band, not the two-binary-free exceptional sectors.

## Four-word feasibility

For four words the six unordered pairs carry the agreement budgets. In any binary column at least two pairs agree; in a ternary column at least one pair agrees. Consequently four words require m+B≤6ℓ.

Conversely, partition the six pairs of four labels into the three perfect matchings of K4. For a binary column assign one matching: give its two pairs different binary values, so precisely those two pairs agree. Choose counts b_1,b_2,b_3 of the three types, summing to B, each at most ℓ. This is possible since B≤3ℓ (which follows from m+B≤6ℓ and B≤m). Because B≥2 and ℓ≥1, choose the counts with at least two distinct matching types present: take one of each first, then fill remaining capacity. For a ternary column assign one pair to a repeated symbol and give the remaining two words distinct other symbols, so exactly that pair agrees. After the binary columns the remaining pair budget is 6ℓ−2B; this is at least the required m−B ternary columns. Distribute the columns among the pairs without exceeding their remaining capacity. This constructs the four words and every pair has at most ℓ agreements. The examples are actual mixed-alphabet vectors, not abstract packing counts.

Five words, on the other hand, have at least four pair agreements in any binary column (a 3+2 split) and at least two in every ternary column (a 2+2+1 split). There are ten word pairs, so five would force 2(m+B)≤10ℓ. The lower edge of the displayed band forbids that. Any larger class contains five, so four is exact.

## Tiling without remainder

The two distinguished binary columns corresponding to different perfect matchings separate all four labels: their two-bit combinations are all of F₂². Retain those two columns as a key. In every other column, allow an independent additive shift of the constructed four-symbol pattern (modulo two or three as appropriate). For any sector word, its key selects a unique one of the four rows, and then its other coordinates determine a unique shift. The shifted configurations therefore partition the whole sector. Differences and pair agreements are invariant under those shifts. The maximum class-size bound and the tiling consequently attain every sorted partial-sum bound in this band. Other sectors may be optimized independently and reuse the same initial checksum labels.

A concrete new sector: m=8 and h=3 (ℓ=2), with B=3 or 4, has largest classes of size four and a balanced optimum, while B=5 falls outside the quadruple band. This is a check on the 1440 finite erasure model, not a statement about primality or the Gilbreath leading wall.
