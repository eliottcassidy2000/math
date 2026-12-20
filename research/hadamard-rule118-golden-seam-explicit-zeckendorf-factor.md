# An explicit Zeckendorf factor for Rule 118's three-tick seam

[Euclid's seam graph](https://github.com/eliottcassidy2000/abstract-structures/blob/df5e1353c216f34a713195aa3153acab28176c5b/abstract-concepts/rule118-period-three-seams-golden-entropy.md) gives one route of each length 1, 3 and 4 advancing a marked time phase. It admits a site-by-site factor to the Fibonacci binary shift (binary words with no adjacent 1s). The factor is generically three-to-one; the three lifts are the named time phases. After forgetting time phase it is generically one-to-one, with the only ambiguity a left-infinite domino tail. It is not a conjugacy on all points.

Write A=0 and B=10 for the usual unique tiling of a Fibonacci word into zero tiles and one-followed-by-zero tiles: every 1 is attached to the zero immediately after it, leaving all other zeros as A. Encode the seam's three routes by the prefix code

    length 1: A=0
    length 3: BA=100
    length 4: BB=1010.

This is a local map on the seam graph, not just an equality of generating functions: the long branches share an opening edge labeled 1 and a closing edge labeled 0. Label the direct middle edge of the length-three route 0, and the two detour edges of the length-four route 0,1. The short route is labeled 0. Apply the same labels at each time rotation. Concatenation produces exactly legal Fibonacci words, because each route word ends in zero and neither long route contains adjacent ones. Edge labels are a local function of the named neighboring column states; any starting position may lie inside a route.

Decode by grouping A/B tiles greedily: a starting A ends its own route, and a starting B absorbs the next tile. Every A terminates a route regardless of how it was grouped, so the boundaries after A tiles synchronize the parse. If there are arbitrarily far-left A tiles, this gives a unique bi-infinite grouping. If there is a left-infinite B tail, choose either of its two pairings and continue greedily; after the first A on its right, if any, both groupings agree. Thus the only grouping ambiguity is exactly the two phases of a left-infinite B tail. An arbitrary phase at one route boundary determines the entire three-phase coloring, giving exactly three lifts for the unique grouping and six in the two-grouping case, on the nonzero seam component. The isolated zero history, if included and labeled zero, is an additional preimage of the all-zero word.

For a labeled spatial ring with at least one A tile, the grouping is unique around the ring, and a compatible nonzero Rule 118 diagram exists iff its number of codewords is divisible by 3. If it exists there are exactly three colored lifts: the boundary phase returns precisely after a multiple of three advances. For an all-B ring, a pairing on the ring exists iff the number of B tiles is even, and a colored lift exists iff that number is divisible by 6; in that case the two pairings give six lifts. Therefore the obstruction lives in the marked clock and is not encoded in the Fibonacci entropy. For example the all-zero Fibonacci ring has no nonzero seam lift at length 1, yet it has three at length 3.

This classifies equilibrium seam codings, not the dynamical basin of Rule 118 or the Rule 30 center.
