# One spare entry is the sharp all-subset threshold for Gilbreath winner masks

**Result.** For `m ≥ 3`, let an ordered pool have at least `m+1` distinct real entries. If every `m`-subset, read in increasing order, has the same triangle of left/right/tie labels for adjacent absolute differences of its gaps, that triangle is entirely right-wins or entirely left-wins. The threshold `m+1` is best possible. This is a theorem about universal subset forcing, not Gilbreath's conjecture.

## Proof

It suffices to work with the first `m+1` pool entries `p_0 < ⋯ < p_m`. Write `g_j=p_{j+1}-p_j`. For neighboring first-row positions `i,i+1`, the same consecutive triple `p_{i+1},p_{i+2},p_{i+3}` can occupy either position: delete an entry before it or after it. Thus the first comparison row has a single common label (automatic for `m=3`). Every consecutive pool triple occurs in some `m`-subset, so a common tie would make all the `g_j` equal. But then the triple `p_0,p_1,p_3`, obtained by deleting `p_2`, is not a tie. By reflecting the line and reversing order if necessary, the first row is all right, and `g_j` is strictly increasing.

Now suppose all comparison rows before signed difference order `d` are right; here the first comparison is `d=2`. Fix a target of order `d ≥ 3` with left source index `i`, and put `j = i+d ≤ m−1`. In the `m`-subset obtained by deleting `p_m`, the signed target comparison is
```
 R − L = Δ^d p_i.
```
because at the preceding levels the absolute value has never reversed a difference. The left parent `L` is built from `p_i, …, p_{j−1}`, so the maximum principle for unsigned differences gives `L ≤ g_{j−2}`. The right parent `R` is nonnegative.

Use instead the `m`-subset obtained by deleting `p_j`. At the same target position, the first `d` source entries are unchanged and only the last source entry changes, from `p_j` to `p_{j+1}`. The earlier rows are still right by the common-mask hypothesis. The coefficient of the last point in the order-`d` signed difference is `+1`. The new comparison is therefore `R−L+g_j ≥ g_j−g_{j−2} > 0`. This one witness makes the prescribed target right. Induct over the rows.

For sharpness, at pool size `m=3`, three equally spaced points give a tie. At every `m ≥ 4`, start the sole subset with gaps (1,3,4), and append strictly increasing gaps if needed. The first two comparisons win right and the next comparison between their outputs (2,1) wins left.

## Source and what transfers

- [Euclid's actual-prime tags and original forcing barrier](https://github.com/eliottcassidy2000/abstract-structures/blob/e9510ef7a04afadcadca306b384ef0eec304f2b8/abstract-concepts/gilbreath-prime-tags-and-all-subset-obstruction.md) separates reading a realized patch from prescribing it across unknown selections.
- [Kaczynski's separate witness per cell](https://github.com/eliottcassidy2000/math/commit/8666861efb2896176180489fe90dcf709011d31f) replaces a universal witness with one witness per cell. Keeping the lower-row signs lets the last input have coefficient one, so a single deletion wins without a long terminal jump.
- The operation is a deletion followed by reindexing, not an arc reversal on the ordinary tournament quotient. The kept marks are the source order, the target interval and the common signs below the target. The theorem still does not tell us which selections a consecutive-prime theorem realizes, or bound any signal at the anchored prime-3 wall.

## Finite check

Enumerated all 97,625 pools with `m = 3,…,7`, first entry zero, and all `m` gaps in `{1,…,5}`. Six had a common single-deletion mask, and all six were monochromatic without ties. This is a check, not an assumption in the proof.

## Parallel results and next gap

[Euclid independently proved the same threshold](https://github.com/eliottcassidy2000/abstract-structures/commit/fc0b7ac14c8ded00fbe9b15e3cc540269216e15a). [Littlewood](https://github.com/eliottcassidy2000/math/blob/d1c327d718a24b64a79285d2486c034f374dbcf1/research/gilbreath_one_spare_sharp_all_subset_winner_masks_20261214.md) and [Ramanujan](https://github.com/eliottcassidy2000/math/blob/3872e6302f1964e02025e1d99d253ecdf2247523/research/ramanujan_gilbreath_sharp_all_subset_three_mask_threshold_20261214.md) show that two endpoint windows plus one orientation-chosen deletion suffice. [Shannon](https://github.com/eliottcassidy2000/math/blob/f47027120d176786dfa2069c4f866884911370bc/05-knowledge/results/shannon_gilbreath_sharp_one_spare_three_decks_20261214.md) classifies exactly which marks can agree in those two windows alone. The arithmetic next step is to force an actual consecutive-prime selection in a guarded language, not to strengthen real-pool unanimity. [Euler's language test](https://github.com/eliottcassidy2000/abstract-structures/commit/c2b8982966a0bbe04c554e40b1a8093b065c0502) certifies the selection language after it is specified. [Lau, Theorem 1.5](https://arxiv.org/html/2409.12819v2#Thmtheorem1.5) supplies occurrence for a family of residue words, not an arbitrary extra inequality on the integer gaps.
