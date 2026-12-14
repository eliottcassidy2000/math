# Physical common suffixes reset fewer states than freely chosen midpoint folds

This extends [Euler’s exact uncertainty-interval test](https://github.com/eliottcassidy2000/abstract-structures/commit/68d3aa20da2ceb4329323fbdf82e0caf42173752) and the [sorted two-height test](https://github.com/eliottcassidy2000/math/commit/b8e519d34976c7d3b8487864be9f4e258a8013f6). A freely chosen driver may be a midpoint. A driver read from both edges of a single difference triangle must also lift to that triangle. Here that second requirement cuts the capacity strictly.

**Definitions.** Write D for adjacent absolute differences and F_e(x)=|x−e|. Call a driver word of length s *physical* if a nonnegative integral row of length s has equal left and right endpoints at every depth, and the word records these endpoints in chronological order. This is exactly the portion of the central difference triangle on which the two merger drivers agree at every remaining depth. For p=0,1 let C_s(p) be the largest number N for which a physical word resets the whole uncertainty set {p,p+2,…,p+2(N−1)} to one height. This is not the same as actual-prime prefix reachability. Without a physical constraint, Euler’s envelope cannot be made smaller from the charge information alone: for prefix sum T≥d, input T−d and two drivers (T−b,b), taking 0≤b≤floor(d/2) realizes all the heights d−2b.

## Forced bottom geometry

Every physical word with s≥4 ends b,b,0. Indeed at depth with four cells the row is (u,v,w,u); its first differenced row is (b,|v−w|,b). Since |u−v|=|u−w|=b, either v=w or |v−w|=2b, so the final three driver readings are b,b,0.

One fold has at most two preimages at any height. Two repeated folds F_b² have only three branches: x, 2b−x, x−2b on [0,b], [b,2b], [2b,∞). Thus a repeated pair can reset at most three heights, not four. The only step-two progression of three heights that it can reset is {1,3,5}, with b=2. To see uniqueness, the three distinct preimages of one output y must be y,2b−y,2b+y, with y∈(0,b); their spacings being 2 forces y=1 and b=2. In particular C_s(p)≤3·2^(s−3). Before the repeated pair, equality would need only midpoint folds (they alone halve an even-sized progression exactly).

## First strict loss is a parity obstruction at width six

For s=6, the preceding three folds would have to take N=23 or 24 to size 12, then size 6, then {1,3,5}, by the maximal fiber bounds. The two latter folds are forced midpoint folds; the first of these maps any step-two size-12 input to {1,3,5,7,9,11}, so the final midpoint is 6. If the size-12 input's minimum is 0, its midpoint is 11; if 1, it is 12. Thus the last five drivers would be (11,6,2,2,0) or (12,6,2,2,0).

If a length-five row v has a predecessor with equal endpoints, then Σv is even: in a predecessor lift the signed increments ±v_j sum to zero. Modulo two the sum of a length-five row is d_0 + d_3 + d_4, where d_i are its left-edge drivers (invert the Pascal difference map, or expand the two coefficients equal to 5 and the terminal coefficient 1). Thus (11,6,2,2,0) is impossible. In the other case all entries of v are even because all its left-edge drivers are even, again by the triangular Pascal map. Divide v by two before using the signed-increment equation: now its sum is odd, since the divided drivers are (6,3,1,1,0). Neither tail lifts.

Sharpness at 22 is explicit: for (21,11,7,7,11,21) or (22,12,8,8,12,22) the common readings are (21+p,10,6,2,2,0). At the first three folds the set sizes go 22,11,6,3; the three remaining steps reset it. These are positive rows, not claims of consecutive-prime realization.

## Exact small capacities and actual consecutive-prime comparison

The [replay](https://github.com/eliottcassidy2000/math/commit/c20e2869cd208176231acfc1ca6bd11519a68cb6) checks the upper regime exactly. At each early fold the driver must strictly shrink the progression: if there are N>3·2^(s−4) starting points, skipping any early shrink leaves too many for the remaining folds. So the early driver search is confined to the integers strictly between the current endpoints. Since the tested N also exceeds 2·2^(s−3), the last pair must reset exactly three points, hence its input and driver are forced. A backward lift starts at the terminal row (0) and reconstructs each predecessor by taking every nonnegative signed step, starting and ending at its required driver. This decides physicality without a guessed height cap. Previously computed smaller capacities safely prune the images because every image has minimum 0 or 1. Monotonicity in N shows that descending from the upper bounds to the first witnessed N gives the maximum.

| s | Exact C_s(0)=C_s(1) | Actual common-edge packets through 2 million | Their best even/odd N |
|---:|---:|---:|---:|
| 4 | 6 | 725 | 6 / 6 |
| 5 | 12 | 1452 | 11 / 10 |
| 6 | 22 | 202 | 13 / 9 |
| 7 | 44 | 217 | 19 / 15 |
| 8 | 86 | 27 | 12 / 11 |
| 9 | 172 | 36 | 11 / 11 |
| 10 | 342 | 7 | 10 / 9 |
| 11 | 684 | 9 | 13 / 13 |

Example at width ten: the abstract maximizing even row is (341,171,87,47,31,31,47,87,171,341). The actual prime packet starting at 1269911 has width ten and drivers (6,3,2,1,1,1,1,1,1,0); its largest even-input reset set has only ten points. The width-four prime packet starting at 15091 actually attains the abstract even capacity with central half-gaps (5,3,7,5), so palindrome-only screening would miss a sharp prime case.

All longer common suffixes have C_s(p)≤342·2^(s−10) for s≥10: reach the final ten with at least ceil(N/2^(s−10)) points unless the image is singleton, a case where the same preimage bound still applies. A sharper recurrence suggested by the table, not proved here, is C_(2m)=4C_(2m−2)−2 and C_(2m+1)=2C_(2m). Prime columns are finite packet statistics; no step here bounds the actual deficit at the anchored prime-3 apex.

**Archive transfers.** The [Catalan lobe argument](https://github.com/eliottcassidy2000/math/commit/6b1549d3851938707316237f07599908ce8c1764) eliminates a physical end block before global optimization; the end block here is b,b,0. The [65-socket converse chart](https://github.com/eliottcassidy2000/math/commit/082e794e2d536817ce73123a1897ee30e3721caf) separates equality of public reports from literal self-converse geometry; the actual prime witness shows equal driver reports do not enforce a palindrome. The [balanced-split Smith seam](https://github.com/eliottcassidy2000/math/commit/e42f286c93e86fb281be8674b67c64264256f5f3) separates a scale factor from a further integral condition; here the scale is the all-even driver word, and the obstruction is visible only after dividing by two.

## Fixed driver budgets: parity-sharpened terminal bound

Combine this with [Euler’s capped-driver and loss-budget note](https://github.com/eliottcassidy2000/math/commit/02a185ea13da9ec76f3b5d90a90f6690acc79f5a). On a nonnegative parity-p progression, F_e loses at most floor((e+1−p)/2) points: only values strictly below e can be the lower members of a reflected pair. The output parity is (p−e) mod 2. For the repeated final pair b,b, these two parity-specific caps add to exactly b, including odd b. Thus if the pair starts with n distinct heights, it finishes with at least max(ceil(n/3), n−b) distinct heights. The cap and the three-branch restriction are separate; to reset a triple both are attained by the unique (input {1,3,5}, b=2) identified above.
