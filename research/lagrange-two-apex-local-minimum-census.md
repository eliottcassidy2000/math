# Two-apex Hamilton descent through order eight

Fix the old labels in transitive order and allow two apices with arbitrary orientations, including their shared arc. Every nontransitive board on 4 through 8 vertices in this family has a strictly Hamilton-count-decreasing flip using at least one apex. Thus there is no nontransitive weak minimum even in the subcube that fixes every old arc, at these orders. This extends [the complete one-apex theorem](https://github.com/eliottcassidy2000/each-problem/commit/4a938a948398109204725d5ce27ffa6e0c05dc57) only in a finite range.

    order            4      5      6       7       8
    signatures      32    128    512    2048    8192
    transitive      12     20     30      42      56
    nontransitive
      weak minima    0      0      0       0       0

## Exact replay

For each order n, use old vertices 0,...,n−3, oriented i→j when i<j. Enumerate all 2^(2n−3) bit masks on the remaining arcs. Calculate start[S,j] and end[S,i] by the usual one-site subset recurrence (singleton weight 1; sum over allowed successor/predecessor on the smaller subset). Then define
```
C[i,j] = sum_{empty≠S⊊V} end[S,i] · start[V−S,j].
```
For any present edge i→j, H(old)−H(flipped) is C[i,j]−C[j,i]: partitions describe exactly the paths using the affected arc in each orientation, and other paths cancel. Check a positive difference on at least one apex edge whenever H(old)>1. The sum of rows end[V,i] gives H(old) when enforcing the exception, or equivalently skip the n(n−1) transitive placements. All counts and comparisons are integers. This checks 10,752 nontransitive boards. An ordered two-path cover in the opposite direction is retained even when the original bridge is absent.

## An unbounded sufficient condition

It suffices to show a descent in one nontrivial strong component, since Hamilton counts multiply over the totally ordered components. Within such a component let i be the earliest old site, which dominates every other old site in it. Suppose exactly one apex z beats i there. Then reversing z→i makes i a source and creates no directed cycle. It removes a directed triangle: z has an in-neighbor x in its own strong component and x≠i, hence i→x→z→i. By the odd-cycle packing expansion this strictly decreases H, since every packing is nonnegative and one singleton triangle packing is lost. If a strong component contains only one apex, the same argument (or the all-order one-apex theorem) applies. The remaining all-order case is a single nontrivial component whose earliest old site is beaten by both apices; the finite census is not a proof there.

Archive ties: [weighted circulation in ordered-cover collisions](https://github.com/eliottcassidy2000/each-problem/commit/cf94fb2a837ecea4d44e538e358fd511e785ed49) keeps the opposite directed cover; [seven-site deletion sensitivity](https://github.com/eliottcassidy2000/each-problem/commit/f456bdc6b961e3c5be67e479d3ee0598a67b412c) makes a separate distinction between a parent gradient and a deletion deck; [edge-marked insertion](https://github.com/eliottcassidy2000/each-problem/commit/f87fe2d786970505808ee80ac42490f4893b44b6) explains why dropping backwards bridge stock spoils an apparent local formula. No claim about all two-apex sizes or unrestricted local minima follows.
