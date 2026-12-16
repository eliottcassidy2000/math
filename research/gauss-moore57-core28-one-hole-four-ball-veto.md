# The 28-cell Moore core cannot have exactly one heavy-rectangle hole

**Conditional finite exclusion.** Combine the [28-site degree and parity calculation](https://github.com/eliottcassidy2000/math/blob/21ae8612c9b75d21842a770ed3d2a91781c6e087/research/moore57-core28-parity-profiles-and-full-rectangle-veto.md) with [Fermat's five-per-line obstruction](https://github.com/eliottcassidy2000/math/blob/1e9b10f5d98361be7c18fa172a5c876530117767/research/moore57-27-adjacent-radius-replay-and-28-dirty-forest.md). If a 397-coclique in the edge grid has a 28-site negative core, a single hole leaves four exterior sites. In fact every heavy line has five sites: six vertices on one line have disjoint closed neighborhoods each of size at least five, which do not fit in 28 sites. Thus each heavy strip has exactly 25 sites and the four exterior sites consist of two corners x,y outside both axes, one row wing R, and one column wing C. The wings lie on the heavy row and column of the hole respectively. Degrees are 6,6,5,5 at these four sites and 4 on each internal site.

## Thirteen charts from the four exterior vertices

Each corner needs an exterior neighbor supplying an outside row and another supplying an outside column, since it can use at most five lines of each type in the rectangle. If the corners were not adjacent, both would have to meet both wings, giving a square. Hence xy is an edge. A corner can have at most one further exterior neighbor: the adjacent corner consumes two extra units beyond the baseline 4×6 and there are only 27 other sites. Each wing requires an outside line of the other type, so the exterior graph is one of:
* two edges xy and RC;
* a path x–y–R–C, up to exchanging corners and transposing;
* a path R–x–y–C.

For the matching, x has a full interior transversal of five. Relabel it to the diagonal and the hole to (0,1). Take x=(5,5), y=(6,6), R=(0,c), C=(r,1); each of r,c can independently be 5,6,7. This covers all exterior-sharing possibilities in nine cases.

For the first path, the end corner x again has a full transversal, giving the same diagonal and hole. The internal corner y is saturated: its neighbor degrees sum to 27. Hence C cannot share y's row. The internal wing R sees one corner and one wing, so its neighbor degree sum is 23, and its four same-line heavy sites use the rest of its allowance. R cannot share its exterior column with either corner. The remaining possibilities are c=7 and r=5 or 7, two cases.

In the second path both corners are saturated. Set x=(5,5), y=(6,6), R=(0,7), C=(7,0), with hole (0,0). The four interior neighbors of x use heavy rows 1–4 (they cannot share R's row across x); their four columns may either contain the hole column or omit it. These are the last two normalizations: choose respectively columns 0–3 or 1–4 in increasing row order, since all nonzero heavy row labels and all nonzero heavy column labels are interchangeable.

## Exact wing-ball search

Apply the same [named radius-two test that vetoed 27 sites](https://github.com/eliottcassidy2000/math/blob/f4c512004e18874f07c4a5699031954a9d2483bb/research/gauss-moore57-core27-two-hole-four-wing-ball-veto.md). Enumerate internal neighbors of all four exterior vertices, preserving degrees, unique lines, and no triangles or squares. The number of permitted destinations that each exterior vertex can miss is exactly 27 minus its same-line sites minus the sum of actual degrees of its neighbors. The route solve fixes one named missing destination at a time or finds an allowable edge from an already fixed neighbor. No other interior edges need be assigned.

There are 11,136 admissible wing-bank assignments for the nine matching cases and 43,938 for the four path cases. None passes. [Standalone replay](gauss-moore57-core28-one-hole-four-ball-replay.mjs).

Together with Littlewood's full-rectangle veto, a 28-site negative core must have **two or three holes**. This leaves the 28-site case, the 397-coclique question, and degree-57 existence open.
