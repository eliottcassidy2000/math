# The full Petersen triangle-repair polynomial

The [six-letter atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/e2051d10e2dc97f16323f839bc3ceca47ebd6f8d/abstract-concepts/petersen-six-letter-repair-templates.md) identifies the host with KG(6,2). [Cauchy's capacity argument](https://github.com/eliottcassidy2000/math/commit/76015230bacc2ef6211b58c49b33a5ca8b2f2c7d) explains the six-insertion maximum. The same marked slots give a closed count throughout the nonmaximal repair range, including the 324 and 96 in the [earlier census](https://github.com/eliottcassidy2000/math/commit/a8aa4e06d968a0afb8444e7bb8de56e2d473de4e).

Fix a triangle of anchors A,B,C that partition the six letters into pairs. Delete its three edges; add only original nonedges. For each legal insertion set with k new edges, give weight z^k. The generating polynomial is
```
F(z) = (1+8z+4z²)^3 − 3 (1+8z+4z²) ((4z+2z²)^2 − 8z²)
     = 1+24z+180z²+464z³+324z⁴+96z⁵+16z⁶.
```

## Why the local rule is complete

Every original nonedge has three common neighbors. The triangle deletion only changes this for a nonedge joining an anchor to an exterior pair meeting that anchor. In fact every such spoke has exactly two surviving wedges, while a nonedge between two exterior vertices has unchanged codegree three. The deletion removes no old page except the deleted triangle itself, so each retained edge still has its original one page.

At A, an AB spoke uses two of A's four exterior BC neighbors, with the B-letter in the opposite column; an AC spoke uses an intersecting perpendicular pair, using the C-letter instead. So mixing target types at one anchor overuses some old spoke. Two spokes aimed at B must use different B-letters to have disjoint old supports, and must use the same A-letter, else their new exterior endpoints are disjoint, create an additional triangle and give a third page to both new edges. Thus the local choices are skip, one spoke (two target types, four letter choices each), or a double spoke (two target types, two common source letters each). These yield the factor 1+8z+4z².

There is no triangle containing two allowed new spokes: if they share an anchor their exterior vertices intersect, and if they use two anchors the old anchor edge is deleted. The remaining capacity test is therefore an old exterior edge getting two new pages. Its two exterior endpoints must have distinct types AB and CB for a common target B, and must have different B-letters to be disjoint; exactly that pair of new spokes makes it gain two pages. Thus two senders into B are legal if and only if both send singles and their B-letters agree. A double into B forbids every other sender into B.

For a specified target B, the two other anchors can send to it in (4z+2z²)^2 weighted ways. The permitted common-letter single pairs contribute 2·2·2 z². The remaining anchor's choice is arbitrary for counting this bad event. Bad events for different targets are disjoint because they would need at least four active sources and there are just three. Subtraction gives the displayed polynomial, with no graph search. The third edge interval is not a bound on #600: this is an exact neighborhood of one named triangle in a fixed host.
