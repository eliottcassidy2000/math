# Mixed cross-band parity needs no chords, but does need fresh reports rather than fresh components

Consider the [pooled endpoint model](https://github.com/eliottcassidy2000/math/blob/5f32b3620c36082a8a44c30496aad4e6c6b9ba2f/research/cross-band-endpoint-parity-pentagon-tetrahedron.md) with the further restriction that each board of order m offers **only the m edges of one specified cycle**, not arbitrary comparisons. A report may take one cycle edge or omit each board and output their XOR. Only the complete tuple must be fresh. At most one board is active, an active cut is arbitrary, and at most one pooled report lies. Let n>=4 be the largest order and assume at least one smaller board of order m>=3.

**The exact adaptive cost is n+1, even with no chords and no edit on the largest boards.** In the fixed n-row opening class (only the final report may adapt), a smaller cycle supplies at most
```
F(n,m) = n if n>=2m−2;  otherwise 2(n−m)
```
flexible slots. The openings can attain n+1 in that class iff the sum of these capacities across the smaller boards is at least n. Largest-order boards have no flexible slots. In particular triangle plus pentagon takes six, and a 6-cycle plus a 7-cycle takes eight adaptively but cannot do it with one fixed opening.

## Adaptive construction

On the zero path take the full cycle on each board, placing a smaller m-cycle in slots 1,…,m and omitting it thereafter. Two reported positives certify nonzero. If there are n zero reports, certify zero: any nonzero word on a cycle has at least two ones.

Suppose the first positive is at slot j. Pick one smaller board. If it was omitted in slot j, append a copy of row j with an arbitrary extra edge on that board. If it was not omitted, add its slot-j edge to one unused upcoming slot after its normal m-cycle finishes. Such a slot exists because j<=m<n. At the final extra slot copy row j, but omit the selected smaller board. These are fresh tuples: the largest-cycle edges are distinct except for the final copy, and the copied row differs at the selected smaller board. Rows other than j now cover a full cycle on every board. If all those reports are zero, the active board could not have had a nonzero cut, since at least two true positives would have been erased by at most one lie. Otherwise there are two positive reports and the answer is nonzero.

For the lower bound, on the all-zero path the restriction to any largest board must already distinguish zero with one lie from every nonzero cut, so the replies of every nonzero cut there have weight at least two. That requires at least n queries: a connected spanning simple edge graph with no bridges needs at least n edges, and duplicates cannot avoid the same degree count with multiplicity. On an n-query opening the only possible covering of the cycle is one use per edge (omitting an edge would require every remaining edge twice, since even weight-two cycle words are possible). Reporting one on the last opening query is then consistent both with zero spending a lie and with an even weight-two rival spending a lie at its other position. Therefore cost n is impossible.

## Exact fixed-opening slot law

On each largest cycle, zero-path feasibility forces using its cycle edges once. If slot j reports the sole positive, a candidate on a largest board can be any true even-weight opening word with two ones, one at j. To distinguish every such candidate from zero, the decisive final tuple must use that board's same edge as in j: another edge misses some weight-two rival, and omission misses all. A fresh tuple must therefore change at least one smaller component.

For a smaller board let r_e be the multiplicity of edge e in the n opening rows. At most one edge may be omitted; with one omission, every other edge must occur at least twice to protect against its pair with the omitted edge. In this case all slots are flexible: an edge with multiplicity two has only the one weight-two rival pairing it with the omitted edge, which can replace it in a final tuple. At repeated edges of higher multiplicity or omitted slots, no such rival constrains the replacement.

If all edges are read, let a be the number of edges occurring just once. A slot on a repeated edge is flexible, as is a slot that omits the board. A singly read edge is flexible if a<=2: in the only constrained case, replace it by the other singleton edge. If a>=3 it is blocked, since its weight-two rivals with two other singleton edges admit no common alternative comparison. Necessarily a>=2m−n, so for n<2m−2 at most 2(n−m) slots are flexible, with equality by doubling n−m edges and using the rest once. Their slot positions are freely permutable. For n>=2m−2, choose at most two singleton edges and obtain all n slots. This proves the union criterion, since one board can be changed while keeping all other board components exactly as in j.

## When component reuse is forbidden

This gain is not a literal raw-cell protocol. If every underlying cycle edge is usable at most once globally, two inputs differing by a cut supported on any two named cycle edges admit a common transcript at one lie. On the all-zero transcript, answer truthfully zero until the first of the two edges is encountered; mark just that report positive, and answer zero afterward. Each input disagrees with at most one reported value, regardless of future adaptive choices. If neither edge is encountered, all zeros already collide. So no number of such reports suffices under the stronger freshness rule. Collatz descent remains a different question.