# The 24-tile Mondrian layout: exact affine collision spectrum

**Scope.** This is an exact calculation for one rectangular layout and a proof about affine rescaling, not a new proof of the global piece-count lower bound. [Slaughter's coordinates and attribution](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/tree/1560b50294a73f1dab4d3aaaf141dafbf181c64a) trace the pattern to the upstream square. The source independently verifies its construction and primitive affine scale; its reported global minimum uses a separate computer-assisted exclusion.

## A multiplicative table replaces geometry for shape collisions

Let the canvas be W×H and the tiles have widths w_i, heights h_i and common area A. Stretch the horizontal axis by λ>0, leaving the vertical axis unchanged. The graph, overlaps and equal areas are unchanged. There are no same-orientation congruences if the widths were distinct. A rotated congruence between i and j requires λw_i=h_j and λw_j=h_i. Both equations are equivalent to λw_iw_j=A. The diagonal i=j gives precisely the square-tile condition. Thus the complete forbidden set is the reciprocal upper triangle of the width multiplication table, scaled by A. The corresponding canvas aspect ratio is (W/H)λ. This is a literal multiplication-table dictionary, not an inference from the number 24. Every rational nonforbidden stretch gives an integral realization by clearing denominators.

For the displayed 16,128×13,200 certificate, the 300 unordered pairs with repetitions give **262** distinct forbidden stretch factors: 228 have one pair, 30 have two, and four have three. Twenty-four factors have a square tile, and two of those also have a rotated pair. The four triple collisions are:

| horizontal factor | tile pairs |
| --- | --- |
| 8/7 | (8,13), (10,22), (18,21) |
| 24/35 | (9,17), (11,21), (12,16) |
| 6/7 | (10,16), (11,20), (12,23) |
| 11/14 | (13,19), (16,17), (21,22) |

The maximal open interval of strict admissibility containing the **square canvas** is **(3024/3025, 441/440)** in width/height. At the lower endpoint tiles 4 and 9 become rotated congruent; at the upper endpoint tiles 1 and 3 do. There is no square or rotated pair at aspect 1. These endpoints are immediate neighbors in the exact sorted table, not bounds produced by sampling. At the primitive rectangular scale (halve the original height), the two clashes are (1,11) and (2,18), agreeing with the source's primitive-scale obstruction. This different scale lies outside the square-containing chamber.

## No geometric symmetry is being counted

Every isometry preserving a strictly perfect tiling must fix each tile setwise, since all tiles have different shapes up to rotation. A nontrivial rotation of the outside rectangle would put all tile centers at the rotation center, impossible for disjoint interiors. An axis reflection would put every center on the same midline. A slice parallel to that midline then meets every tile in its interior except at finitely many side positions. More explicitly, for a vertical reflection all horizontal tile intervals contain the midline in their interiors, so their vertical interiors are disjoint; at any generic height the only tile present must span the full canvas width. Equal area makes all these strips congruent. The horizontal case is analogous. A diagonal reflection of a square would require each individual tile to be square. Thus the isometry group is trivial for a strictly perfect arrangement with more than one tile. Neither S4 nor the binary tetrahedral group acts through geometric symmetries of this tiling.

## Integer replay

```python
# Run with the upstream construction/rectangular24_coordinates.csv.
from csv import DictReader
from collections import defaultdict, Counter
from fractions import Fraction
from itertools import combinations_with_replacement, combinations
from sys import argv
with open(argv[1], newline="") as f:
    tiles = [tuple(int(r[k]) for k in ("id","x","y","width","height"))
             for r in DictReader(f)]
W, H, A = 16128, 13200, 8870400
assert len(tiles) == 24 and len({w for _,x,y,w,h in tiles}) == 24
assert all(w*h == A and w>0 and h>0 and
           0<=x<=W-w and 0<=y<=H-h for _,x,y,w,h in tiles)
for (_,x,y,w,h), (_,X,Y,u,v) in combinations(tiles,2):
    assert x+w<=X or X+u<=x or y+h<=Y or Y+v<=y
assert len(tiles)*A == W*H
f = defaultdict(list)
for (i,x,y,w,h), (j,X,Y,u,v) in combinations_with_replacement(tiles,2):
    f[Fraction(W*A,H*w*u)].append((i,j))
assert Counter(map(len,f.values())) == {1:228,2:30,3:4}
assert sum(any(i==j for i,j in pairs) for pairs in f.values()) == 24
assert sum(any(i==j for i,j in pairs) and any(i!=j for i,j in pairs)
           for pairs in f.values()) == 2
assert 1 not in f and Fraction(W,H) not in f
lo = max(r for r in f if r<1)
hi = min(r for r in f if r>1)
assert (lo,hi) == (Fraction(3024,3025),Fraction(441,440))
assert f[lo] == [(4,9)] and f[hi] == [(1,3)]
assert f[Fraction(2*W,H)] == [(1,11),(2,18)]
```
