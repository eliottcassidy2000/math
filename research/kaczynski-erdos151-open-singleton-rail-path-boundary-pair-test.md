# Open singleton rail path repair: the exact final two-pair obstruction

This follows the [all closed singleton rail cycles reduction](https://github.com/eliottcassidy2000/math/commit/4addcd57571bf7e4a4c854983ff81524997cd789), obtained independently also in [Shannon's proof](https://github.com/eliottcassidy2000/math/commit/ae23231c80406341cd8a28fce99c7b5175f26f1b). The same circle-cut ordering handles an **open** full-singleton path, with precisely one remaining terminal pair test. This is useful for nonfresh receiver collisions.

## The open-path theorem

Let v_1 -> ... -> v_k be distinct physical centers in the four full singleton rail charts, with each interior predecessor/successor the indicated neighbors. Let p be the marked predecessor of v_1 and t the distinguished successor B0 of v_k, both outside S={v_1,...,v_k}. They may coincide. At each center the four A marks and three ordinary B sites are the two shores after removing its predecessor and successor. Arbitrary other center chords allowed by the charts may be present.

Freeze a legal triangle-NAE coloring of G-S. At the final center v_k, the four neighbors common to its successor t are its two A twins and its two B ends. Look only at the members of those pairs that are OUTSIDE S, and record the frozen colors of their edges from t.

**If either exterior pair is not a split (does not contain both colors), the frozen coloring extends to all of G.** More precisely, the ordered-shore construction below fails in both complementary phases exactly when both pairs are entirely exterior and each carries one 0 and one 1 from t. Failure of this construction does not assert nonextendibility by other colorings.

## Physical extension

First do phase 0. Every spoke from a center to an exterior A vertex is colored 0, and every ordinary exterior B spoke is colored 1. Exceptions are the boundary edges p-v_1 and v_k-t, which are not among those ordinary shores.

Color all interior rail edges 1 and the entering boundary edge p-v_1 also 1. Color center chords A-A by 0 and B-B by 1. A chord of opposite type is free; orient it A-end -> B-end and give it color 0 if its direction is forward in the order v_1,...,v_k, 1 otherwise. This is exactly the ordinary closed-rail extension, using the path order. Every all-center triangle is safe by the earlier proof. Every triangle with one center and ordinary exterior spokes is safe, as the reduced link is bipartite. Every triangle containing an interior rail and one exterior neighbor is safe because the receiving A spoke is 0. Every triangle involving an ordinary chord and ordinary exterior spokes is safe by the established same-shore/opposite-shore rule.

It remains to check the two boundary edges and those chord triangles having an exceptional boundary vertex as the exterior site.

* Entering boundary edge p-v_1: all common neighbors are A at v_1. Exterior ones have spoke 0 against the entering edge's 1. If a common neighbor w is a center, v_1-w cannot be a rail (predecessor and successor nonadjacent), and has type A at v_1. If A-A it gets 0; otherwise it is a free arrow v_1->w and is forward because v_1 is first. Again it gets 0. Thus every entering triangle is safe, even if p=w's other special boundary neighbor.
* Leaving edge v_k-t, with common neighbor w a different center: w is not v_k's predecessor, since predecessor and successor are nonadjacent. Hence v_k-w is a chord. If t is an ordinary exterior neighbor of w, it has the opposite shore from v_k in w's reduced link, because t and v_k are adjacent. If w sees v_k as A, w-t is 1. The chord is either A-A=0, or free w->v_k and forward, color 0. If w sees v_k as B, w-t is 0. The chord is either B-B=1, or free v_k->w and backward, color 1. Thus these two triangle edges are opposite, independent of the color chosen on v_k-t. The only exception is t=p and w=v_1, in which case the same triangle was already made safe by the entering-edge rule (its chord has type A at v_1 and color 0). No other interior center has t as predecessor or successor.

We therefore need only paint v_k-t to satisfy triangles whose third site is exterior. In phase 0 an A twin can create a color-0 agreement precisely when its frozen t-spoke is 0; a B end creates a color-1 agreement precisely when its frozen t-spoke is 1. A suitable boundary-edge bit exists unless both forms of agreement occur. In phase 1 complement all of the assigned color rules (not frozen exterior colors). Now the potential conflicting agreements occur for A-twin t-spoke 1 and B-end t-spoke 0. Both phases fail iff the exterior A pair has both 0 and 1 and the exterior B pair also has both 0 and 1. If any of the four common sites belongs to S the relevant exterior pair has size <=1 and cannot be a split. Hence one phase always works in that nonfresh-contact case.

The reasoning also covers k=1 (no center chords; entering and leaving exterior neighbors are nonadjacent). The entering and leaving edge may both touch the same p=t only if the physical chart allows distinct predecessor/successor ports; since the chart requires them distinct, k=1 then has p!=t.

## Consequences for a minimum obstruction

A full singleton rail continuation cannot loop, by the all-length closed-cycle theorem. Moreover every open consecutive singleton path in a hypothetical minimum obstruction must have an outgoing successor with **all four marked common sites outside the path** and, for every frozen exterior coloring, a split on each named pair. Otherwise the entire path can be removed and reinserted by the ordered-shore rule. In particular a nonfresh contact that makes an earlier center a common neighbor of the last rail edge is automatically repairable, even though the receiver is not fresh in the strongest earlier sense.

This is not a proof that the last successor must itself be a full singleton center: a nonsingleton bank may consist entirely of split-split words. The unresolved exit is therefore precisely the continuing pair-split boundary, rather than arbitrary cyclic continuation or arbitrary nonfresh contact.

Archive comparison: the [one-center-two-flanks leg-swap geometry](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/three_to_five_duality_berggren_platonic_petersen_faces_20261208.md) keeps an inherited pairing of opposing types; the [9/4 signed factorization hexagon](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/factorization_9_4_hexagon_19_20261208/README.md) keeps the sign of an ordered transition rather than its scalar count; the [marked Young route cut](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/gilbreath-marked-toll-young-cut.md) preserves named endpoints and assigns every adjacent move in one common frame. Here that common ordered frame makes the entire interior of a potentially long path harmless while isolating just two boundary pair comparisons.

Scope: exact open-path reduction for the specified four marked singleton charts. General Erdős #151 remains open.
