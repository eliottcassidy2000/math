# Exact fresh seam rank for one hole in the first third

Close the proposed upper bound in [Cauchy's fresh-rank lower bound](https://github.com/eliottcassidy2000/math/blob/a340d6b39a3e4f0b39e02cd7836d54f64503fa9b/research/cauchy-gilbreath-one-sided-single-hole-seam-rank-lower-bound.md). This compares the [central-hole reflection law](https://github.com/eliottcassidy2000/math/blob/382a061fe688853107278c1a8f0695d02ba43d7a/research/gilbreath-three-letter-private-ports-and-two-letter-rank-drop.md#all-height-central-hole-theorem-extension) with the [first-third one-letter atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/77d3680a10faf7e5adaee8b0fa2c68d8de003356/abstract-concepts/gilbreath-hidden-split-one-sided-hole-threshold.md) without assuming the two languages have the same cuts.

For S={0,...,D} minus {h}, with D>=3h>=3, the exact Boolean rank of the 2 by 2 difference-word seam is
```
D − floor((D−1)/2) + floor((D−h)/2).
```
The new upper bound comes from merging every mirrored pair s,t=D−s with 0<t−s<h. More strongly, the single old starting value t+1 reads **every** two-letter word readable from exactly one of s,t. It therefore witnesses all crossed pairs from that proposed merge simultaneously.

## Proof of the common witness

Write delta=t−s. Then s>h, 1<=delta<=h−1, t+1<=D. Start and both subsequent vertices of a read lie in [0,D], excluding h. Reflecting a path about D/2 preserves its two letters. Write (a,b) for the requested differences.

**Readable at s but not t.** Reflect a valid path into a full-interval path starting at t, ending in intermediate/terminal points x,y. At least one of x,y is h, else it would already work at t. Translate both x,y by +1; the move also translates t to t+1. If this fails, the other point was D or h−1, so b is D−h or 1.
- For b=1 every intermediate other than h has a valid neighbor. The reflected intermediate must equal h (otherwise t works); its shifted value h+1 works.
- For b=D−h the valid intermediates are exactly [0,h−1] and [D−h,D−1]. If x=h then a=t−h, and t+a=D+delta−h is a valid intermediate already at t. If x=D then a=s, and t−a=delta is valid at t. Both contradict exclusivity.

**Readable at t but not s.** Take a valid path from t with intermediate and terminal x,y. At least one is H=D−h, since the reflection fails at s. Translation by +1 can fail only if the other is D or h−1.
- If {x,y}={H,D}, then b=h. For x=H, a=s−h; starting at s, the other intermediate 2s−h can go up h to 2s. For x=D, a=s; starting at s, intermediate 2s can go down h. The numbers are allowed, since 2s−h=D−delta−h>=h+1 and 2s<=D. So neither orientation was exclusive.
- If {x,y}={H,h−1}, then b=D−2h+1. When x=H, a=s−h. For delta<=h−2, starting at t+1 use the intermediate t+1−a=h+delta+1 and add b, ending at D−h+delta+2<=D. Both are above h. When delta=h−1, starting at s instead gives intermediate 2s−h=b, then terminal 0, contradicting exclusivity.
- In the reverse orientation x=h−1, a=t−h+1. For delta<=h−2, starting at t+1 use intermediate t+1+a=D+delta−h+2<=D, subtracting b to end at h+delta+1. When delta=h−1, starting at s gives intermediate s−a=0, then terminal b>h, again contradicting exclusivity.

Thus t+1 always works. A merge adds only crossed pairs between exclusive words, and these already occur via that old start. The selected merges are disjoint, and each replacement rectangle independently stays inside the original support, so all may be done simultaneously. They save exactly floor((D−1)/2)−floor((D−h)/2) native rectangles. The cited fooling set gives the same lower bound for arbitrary fresh rectangles. This proves the exact rank on the entire first-third range.

The common-witness lemma was also independently checked as a single unsatisfiable quantifier-free integer-linear formula: for each start z, admissibility means one of the four pairs x=z±a, y=x±b belongs to S². Ask for one exclusive word at each port with at least one failing at t+1. The formula is unsatisfiable without bounding D. That check is a cross-check, not the basis of the proof above. The uniform direct-product menu is not an assertion about consecutive primes.
