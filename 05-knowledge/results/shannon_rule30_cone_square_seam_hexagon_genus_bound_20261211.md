# Rule 30 cone genus: a square seam and a hexagonal wing

The orientable genus of the unthinned causal wiring at depth T is at most floor((T-1)^2/4) for T>=1 (the isolated root at T=0 is planar). The correction to T^2/4 in this upper bound is -T/2, rather than +T/4 for [Lagrange's first rotation](https://github.com/eliottcassidy2000/math/commit/2f6416915342ac472553512df3a48fdd031b5194). This is an explicit embedding bound, not an assertion of minimum genus.

## Rotation

Use the second rectangular pattern in [Fermat's six-class census](https://github.com/eliottcassidy2000/math/commit/cf4abb68716ba5c814cab48c3966e7b929cf0f90). Darts 0,1,2,3,4,5 are (-1,1),(0,1),(1,1),(1,-1),(0,-1),(-1,-1).
The color is (x mod 2)+2((t+T+1) mod 2) in the region 0<=t<=T, |x|<=t. Successor words for colors 0,1,2,3 are

    123450 / 501234 / 140253 / 241530.

Delete invalid darts from the cyclic orders. To follow a face, cross its edge then take the successor of its reverse, skipping any invalid darts. The terminal row now has odd local time parity. The faces to count are intact bulk squares, new terminal squares, and side hexagonal walks.

## Six intact types

The table gives each anchor's color and outgoing dart, and the four inequalities for the lifted quadrangle to lie wholly in the region. Their meaning is L<=t<=T-H and -t+A<=x<=t-B. Following the four-step rule at the six anchors exhausts the 24 color/dart pairs without repetition. Hence intact faces can indeed be counted once per anchor.

| Color, dart | L | H | A | B | T=2k | T=2k+1 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0,0 | 1 | 1 | 2 | 0 | k(k-1) | k(k+1) |
| 0,1 | 0 | 1 | 1 | 0 | k² | k(k+1) |
| 0,2 | 0 | 2 | 0 | 0 | (k-1)² | k² |
| 0,5 | 1 | 0 | 2 | 1 | k(k-1) | k² |
| 1,0 | 0 | 2 | 0 | 0 | k(k-1) | k(k-1) |
| 1,2 | 1 | 1 | 0 | 2 | k² | k² |

Here T>=2; count x of the anchor's parity and t of parity 1-T. For example, the first row's offsets from its anchor are (0,0),(-1,1),(-2,0),(-1,-1).

## Boundary words

Each word below lists successive outgoing darts, starting at its given anchor. To verify the table, add the listed dart offsets at each step, take the reverse at the new site, and skip invalid successors. The two exceptional final hexagons use the terminal boundary; their walks can visit one vertex twice but do not repeat a dart.

| Region | Starting site | Range | Dart word |
| --- | --- | --- | --- |
| Terminal square | (x,T-1) | x even, -(T-1)<=x<=T-2 | 2404 |
| Left, even T=2k | (-2j,2j) | 0<=j<k-1 | 100433 |
| Left, even T=2k | (-2j,2j) | j=k-1 | 104033 |
| Right, odd T=2k+1 | (2j+1,2j+1) | 0<=j<k-1 | 122455 |
| Right, odd T=2k+1 | (2j+1,2j+1) | j=k-1 | 124255 |

Every terminal square has a unique dart 2 and is newly closed (its transition out of one terminal vertex skips an invalid dart). Every hexagon has a unique dart 1. Thus these tables count distinct faces, with no overlap between them or with the intact quadrangles. The seam gives T-1 additional squares, making 3T(T-1)/2 squares in all, and the wing gives floor(T/2) hexagons. Exactly 6 ceil(T/2) darts remain after accounting for these faces. At least one more face uses them.

With V=(T+1)^2, E=3T^2 and F>=3T(T-1)/2+floor(T/2)+1, Euler gives g<=k(k-1) at T=2k and g<=k² at T=2k+1. The bipartite Euler lower bound ceil(T^2/4-T+1/2) applies for T>=2, leaving a linear gap. T=1 is a star.

For T=2 through 100, an exact walk of 2,030,094 darts checked all boundary words and found that the displayed rotation always has one remaining face. This replay is not needed for the upper bound. No Rule 30 live-cell statistics were assumed.
