# Exact edge-local refactor: 14 → 10, without enlarging either shore

On [the marked Gilbreath cut](https://github.com/eliottcassidy2000/math/blob/bc1b31812d0eb4918cd85ba0a552a70a8e12c914/research/shannon-gilbreath-conflict-graph-exact-semantic-cut-quotient.md), old-state merges need 11, and [arbitrary replacement](https://github.com/eliottcassidy2000/math/blob/a6e0b7955b168da9dfdb567e8a985c0913137491/research/gilbreath-cut-boolean-rank-nine-vs-eleven.md) needs 9 but may grow neighboring layers. There is a middle operation with exact optimum **10**. For each new state choose a subset of old states' incoming edges, specifically a union of whole old incoming incidence lists. Independently choose a union of whole old outgoing incidence lists. Outside the cut, no vertices or edges change. Each new state then contributes a rectangle X × Y, where X is a union of old prefix-language supports, and Y a union of old suffix-language supports. Count only this specified whole-list model, not arbitrary subsets of edges.

For each nonempty union X, take all columns adjacent to every row in X, and form the union Y of old suffix supports entirely contained there. If Y is nonempty, expand X by the dual rule. Every safe whole-list rectangle is contained in a rectangle obtained this way, and every resulting rectangle is legal. The 14 old rows and columns make this a finite check over 2^14−1 unions.

Masks in order of the linked witness; LSB is index zero:
```
matrix rows [253,367,287,19,15,511,264,36,391,1,12,12,257]
old prefix supports [4671,62,2343,1040,2151,33,33,128,34,44,288,4198,256,3]
old suffix supports [1,2,4,12,8,112,148,36,96,17,131,256,260,40]
closed rectangles (prefix mask, suffix mask)
4927,1 ; 318,3 ; 3511,4 ; 1075,12 ; 3191,8 ; 33,253 ; 163,36 ; 34,367 ; 35,109 ; 44,19 ; 45,17 ; 288,391 ; 291,5 ; 290,263 ; 4454,256
```

Eight individual cells (0,7),(2,2),(2,3),(2,8),(4,1),(7,5),(8,7),(9,0) each belong to exactly one of these closed rectangles, and all eight required rectangles are distinct. They leave only (1,6),(2,4),(3,4). The first needs one of (34,367),(35,109), the latter two one of (44,19),(45,17). Thus at least 10 rectangles are needed, and choosing (34,367),(44,19) with the eight required rectangles attains 10. The construction literally reuses the old incidence lists and needs no shore determinization.

This separates three operational budgets on one arithmetic witness: old-state identification 11, whole-list edge rewiring 10, arbitrary interface rebuild 9. The result is local, not a new coalescence depth or sieve cutoff.
