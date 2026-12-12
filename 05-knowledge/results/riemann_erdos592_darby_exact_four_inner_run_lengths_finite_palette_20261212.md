# Exact lengths of all four inner-endpoint runs still do not give a finite Darby palette

2026-12-12. The [exact-cut separation](https://github.com/eliottcassidy2000/math/commit/30b4aca1b2519e06c35392621b9d951ea16de0a2) gives a countable palette: the middle cumulative cut on the two edges into C is always different. This note proves a different assertion. The values cannot be synchronized, but a finite reader still cannot distinguish them reliably.

**Theorem on Darby's actual Γ₁.** A finite palette cannot avoid a monochromatic triangle if it reads (i) the three interior *marked words*, (ii) the exact lengths of **all four exterior runs belonging to the second endpoint** in the nine-run projection, and (iii) any fixed finite-group products on all exterior runs. It need not use a periodic function of the exact lengths. The two outer runs belonging to the first endpoint are not included among the exact lengths, and exact interior numeric labels are not included in this theorem.

## An independent cofinal choice for each cut

Use the [seven-batch schedule and group program](https://github.com/eliottcassidy2000/math/blob/38f42c3fa3f9ef79c0c837d7ac7987e1198ff2cc/05-knowledge/results/shannon_erdos592_darby_finite_group_exterior_fingerprints_20261212.md). Let L be a multiple of the order of the ordinary mark value U, and add the length read modulo L to the group. Thus the augmented ordinary element has order L. Use p,q,k multiples of L, p>q≥0, k>0. The common projected exterior tuple is still (T^(-1),1,1,1,1,1) in the augmented group. In particular the four exterior runs of the second endpoint each have length a multiple of L.

In each relevant complete batch reserve a final complete spare block, built with identity group value, with its **last finite countdown selector** not yet chosen. Replacing its selector h by a larger h in the same residue modulo L increases the completed batch length by the same difference: after the selector the finite countdown has exactly h steps, and none of their labels affect the number of steps. It keeps the group product. Put this reserved block after the earlier compensation programs; use a fixed number of blocks, selected before the top selector. In the final batch put it also after any surplus top-level blocks, which are neutral. When this last selector is reached, all other contributions to the length of the completed batch are known; choosing h allows every sufficiently large target in its required residue class. No label bound is imposed by a later batch: those labels have not been chosen yet.

Write B1,…,B4 for the four wildcard B batches and C1,…,C7 for the seven C batches. Use the four cumulative cut values (d1,d2,d3,total length), which recover the four exact run lengths by differences. The independent choices are:
```
AB d1      end of B1
AB d2      B1 + B2 + the full B itinerary of length 2p+1
AB d3      end of B3
AB total   end of B4

BC d1,d2,d3  ends of C1,C2,C3 respectively
AC d1,d2,d3  ends of C4,C5,C6 respectively
BC and AC total: the same end of C7
```
Here an end means the cumulative number of that endpoint's coordinates, not the length of the entire merged sequence. The AB d2 line is the only one not tuned by a reserved complete block. Inside B2, use the first finite selector h of B's active block, whose preparation adds h minus the fixed left ordinary length, plus the fixed opening marks. Its residue is already set by the group program. The subsequent B itinerary has exactly 2p+1 labels regardless of its choices, so AB d2 is an affine function of h with slope one. Later B labels in the itinerary can always be chosen above the running bound. The second itinerary selector and closure use their original group congruences; they do not enter the AB d2 count outside the exact itinerary. Thus this cut, too, can hit any sufficiently large multiple of L.

All these choices happen in the global merged order specified by the lift. At each choice, only finitely many labels and program sizes are fixed, and the target can be taken from **any previously specified infinite set of multiples of L**. AC and BC automatically have distinct internal cuts: C1 through C6 are completed successively. Their last cut is the same because their second endpoint is literally the same C. The top selectors and the predetermined number of spare blocks are compatible with arbitrary later length choices, which vary a finite countdown, not an ω²-block count.

## Ramsey on exact lengths, rather than trying to equalize them

For a b-color palette take the finite shift graph on 2^b+1 ordered labels, dilated by L. Each vertex type is E(s,k)=(u^k,u^s t u^s,u^k) for one of these finitely many pairs. For each type separately color the four-element subsets of the positive multiples of L by the palette of that type, the fixed exterior group data, and the length vector given by successive differences of the four sorted numbers. Unachievable observations can be colored arbitrarily; the edges built by the lift have achievable ones.

A finite succession of infinite Ramsey thinnings leaves a single infinite set H on which each of those type colorings is constant. The shift graph forces two adjacent types with the same color. Lift their triangle, at every adjustable step choosing its cumulative cut from H above the current lower bound. All three edges see the assigned constant for their type, even though their exact numerical cuts necessarily differ. The resulting triangle is monochromatic. This contradicts the finite palette assumption, not the earlier countable separating palette.

This handles exact lengths on the **second endpoint**, including its total length. It does not handle the full six-vector: for the first endpoint A shared by AB and AC the two remaining outer run lengths are linked by the lengths of AB's nonempty flanks, so they cannot be chosen as independent cofinal cuts. The unrestricted split question for Erdős #592 remains open.
