# A joint Darby obstruction: exact numeric interiors and all six exact exterior lengths

2026-12-12. This strengthens [the six-length result](https://github.com/eliottcassidy2000/math/blob/34810cc1fffbc8af4ecf47e07b19747bd29e4fcc/05-knowledge/results/littlewood_erdos592_darby_all_six_exact_exterior_lengths_20261212.md). On [Darby's actual Γ₁](https://doi.org/10.1006/jctb.1999.1903), every finite palette reading **every numeric interior label with its mark, all six exact exterior run lengths, and fixed finite-group fingerprints of those exterior runs** gives a monochromatic triangle. This is a joint result, not an inference from separate restrictions. It does not include arbitrary exact numeric label information in the exterior runs or settle Erdős #592.

## One order type for the joint observation

For each interior type (s,t) from the six-length proof, its three marked runs are E(s,t−s). Use the existing normalized exact length parameters X,Y1,Y2,Y3,Y4,W, where W is the total first endpoint length. The abstract choice of a parameter happens when the relevant countdown is specified, even if the realized run finishes later.

The important fact is the following order of choices on **each** of the three edges of the same seven-batch triangle:
```
X, Y1, numeric labels of first interior word, Y2,
numeric labels of middle interior word, Y3,
numeric labels of last interior word, Y4, W.
```
For AB the first interior labels are the first A flank following B1, the second cut is set at B2's active preparation, the middle labels are the A itinerary between the exterior B runs, and the last flank is between B3 and B4. For BC the first three cuts are chosen at C1,C2,C3, interleaved with B's three interior groups. For AC they are chosen at C4,C5,C6, interleaved with A's three inner groups. The shared C total is chosen at C7 after all those groups. The ending order is Y3(AB), final AB flank, Y4(AB)=W(BC), then W(AB)=W(AC), with the latter two values chosen in the final B and A exterior batches. The shared initial parameters are X(AB)=X(AC) before all B/C activity, and X(BC)=Y2(AB) before C1. Thus the local order displayed above holds simultaneously in the three projections.

## All the observed numbers can lie in the same infinite set

Augment the finite group by length modulo L as before, and take types dilated by L. Fix any infinite H of positive multiples of L. In the construction, process the length-parameter decisions and actual label decisions in their chronological order. At a parameter decision, choose its value in H above all earlier observed values and large enough for the corresponding legal selector. This is possible by the cofinal countdown controls from the six-length proof. At a numeric label decision for an interior coordinate, choose its value in H above all earlier observed values and all earlier actual labels. In the first half of each active itinerary, including the triangle closure, all prescribed interior labels are countdown steps and are unconstrained beyond being increasing. The one possible exception is the first ordinary label after that closure: it opens the second ω segment. The group program needs that selector to be congruent modulo L to the right itinerary length, which is p on B and p+k on A. Both are zero modulo L, so that selector too can be taken cofinally in H. Its remaining countdown steps are again unrestricted. All other selectors that control the precise length parameters are exterior wherever used; these need not belong to H. Ordinary padding of the programs is unaffected by the sizes of the exact interior labels.

Thus every edge's displayed sequence is a strictly increasing list from H with exactly the same positional interpretation for its type. Shared observed parameters and shared numeric letters are chosen just once, at their actual decision time. Numeric choices in another edge can raise a lower bound but cannot force a previously unchosen value to be small.

## One Ramsey thinning, now with numeric data included

For a palette of b colors, take the usual finite shift graph on 2^b+1 labels dilated by L. For each of its finitely many types (s,t), color the (6+2t+1)-element subsets of the positive multiples of L by reconstructing the full observation from their sorted entries in the displayed order. Use arbitrary colors on infeasible data. There are 2t+1 numeric labels in the three interiors; the marks are prescribed by the type. Both the lengths and all those labels are therefore determined by the one sorted tuple, along with the fixed group fingerprint. Finitely many infinite Ramsey thinnings leave a common H giving a single color per type. Adjacent shift types of the same color exist, and the ordinal program just proved realizes their triangle using values in H. Its three edges all have that color.

The earlier [exact-cut separation](https://github.com/eliottcassidy2000/math/blob/30b4aca1b2519e06c35392621b9d951ea16de0a2/05-knowledge/results/littlewood_erdos592_darby_exact_exterior_cut_separation_20261212.md) still holds: actual cut values are different. Their *placement in the joint order type*, not their equality, is what can be made invisible to a finite palette. No assertion is made about combining exact lengths with arbitrary finite-state tests of exterior numeric labels.
