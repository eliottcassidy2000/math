# Four distinct unlabeled full-fold probes are necessary and sufficient

Extend the [two unlabeled full-row probes](https://github.com/eliottcassidy2000/abstract-structures/blob/5f6be85363e8d09bfde339639f9ba404792d4840/abstract-concepts/gilbreath-unordered-two-fold-probes-exact-fibers.md). Choose k *distinct positive integer launches*. At every old height x, each traveling height u updates to |u−x|. The observer sees only the multiset of k new heights, including multiplicity, and does not have the old parity row. Fronts have arbitrary positive heights, with no a priori cap. The question is whether fixed launches can reconstruct every finite front exactly.

**The least k is four.** Launch, for example, 1,2,3,5. Every time the observer reads a multiset with three members of one parity and one of the other. That asymmetry in the two counts is exactly what prevents the reflection ambiguity.

## Single-step distance criterion

For a nonempty finite multiset U on the real line, different x,y give the same multiset of distances to U iff U is centrally symmetric about (x+y)/2. In one direction reflection proves equality. In the other, equality of squared-distance sums gives x+y=2 mean(U). Put m=(x+y)/2 and x=m+d, y=m−d. The difference of the two cosh sums of distances is, up to sign,
```
2 sinh(td) · sum_(u in U) sinh(t(u−m)).
```
Since d≠0, this vanishes for every real t only if the centered multiset has matching multiplicities at each ±s: take the largest remaining magnitude, divide by exp(t|s|), and let t→∞, then descend. Thus the only ambiguity is relative to the center of U itself. Also, the sum of squares gives a scalar quadratic for x, so decoding needs at most two candidates and one multiset comparison.

Integer folding preserves the sizes of the two parity classes, possibly exchanging them. If the reflection axis is half-integral, reflection exchanges the classes, requiring equal sizes. If its center is integral, the two classes are individually symmetric; an odd-sized class must contain the center, so both cannot be odd. Sizes 3 and 1 rule out both possibilities at every step. The same criterion works for any even count with unequal odd parity-class sizes. This is a universal synthetic full-row observer, not an assertion that four particular prime-valued launches are available.

## Why three distinct launches cannot do it

Show that an adversary can reach three centrally symmetric traveling heights after at most two common folds, using positive integer old heights. One and two launches are already symmetric. For three launches of the same parity, fold at the midpoint of two. They merge and all remaining heights keep the same parity; a second midpoint fold makes the entire multiset constant.

For mixed parity, translate and if necessary reflect the line so that the same-parity pair is 0,2d and the opposite-parity point w is odd. Every fold position selected below lies in the current convex hull, so it translates back to a nonnegative integer. The initial positions are strictly positive; the first chosen position is positive. Cases:

- If 0<w≤3d, choose an integer x=w−d or w+d in [0,2d]. Then 2|x−w|=|x|+|x−2d|, so the three outputs form a symmetric triple.
- If w>3d and d is odd, choose x=(w+d)/2, lying in [2d,w]; the same midpoint equation holds.
- If w>3d and d is even, first fold at position 1 within this normalized frame. The actual output triple is (1,2d−1,w−1), now with same-parity pair separated by 2(d−1) and midpoint half-gap odd. Normalize by subtracting its minimum; the opposite point is still beyond the pair. One more fold by the first or second case gives symmetry. The minimum after the preliminary fold is 1, so the second position is also positive.

A negative external w is handled by reflecting before applying the cases; internal points are already covered. Once symmetry is reached, two distinct positive old heights reflected about that center yield the same next report. If needed, first perform one shared fold at a sufficiently large positive height to move the center above 1 while preserving symmetry (and integrality or half-integrality). Thus the constructions give different positive fronts with identical full unordered reports. Repeating one launch as a duplicate would tag it by multiplicity and is explicitly excluded.

This uses the successive full multisets, not just first cooling; the available information is deliberately different. Finite prime-window blindness for a first-hit observer and success of the four-port synthetic observer are compatible.
