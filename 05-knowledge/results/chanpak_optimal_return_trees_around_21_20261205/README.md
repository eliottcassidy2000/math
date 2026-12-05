# Optimal return trees on both sides of the 21 gap

The edge types are single arc flip, vertex addition with all comparisons specified, and vertex removal. Each costs one move. Root the upper tree at the established six-site 23 seed (14,60,56,48,33,1); root the lower tree at its flip on pair 02, of height 19. These are adjacency row masks, zero-based. Use minimum-order representatives as terminals, but permit larger orders at intermediate nodes.

Within the upper side keep floor 23, and optimize first the maximum height, then number of moves under that cap. Within the lower side keep cap 19 and optimize first the minimum height (as high as possible), then the number of moves under that floor. These are reversed freely to give return routes; add reverses to delete, and flip is its own inverse. The [previous work](https://github.com/eliottcassidy2000/math/commit/b21267862b904f06c780d23cd28564d760f316c3) proved the upper cap obstruction at 35 and provides the fixed order-eight census. This supplement optimizes lengths and verifies tree consistency.

## Exact trees

[trees.csv](trees.csv) gives both trees, one row per vertex. The upper has 321 distinct tournament classes and covers minimum-order endpoints for every odd height 23–609; the lower has 11 distinct classes and covers all nine realizable positive heights below 21. A target column marks the selected terminal, and the attached cap/floor and distance are the optimized values; blank target marks an intermediate board. Each row and parent contains the complete row-mask board and a move from the parent's labeling; the child may be canonically relabeled after the move. There are no duplicate classes within either tree. For the upper tree the shortest lengths at the minimum cap have distribution 1 zero, 37 one, 247 two, 8 three, 1 four (the last is 189). For all upper targets the cap equals the target except 35, whose cap is 37.

The near-gap branches, listed root to target for readability (stars identify distinct boards at a repeated height):

    upper: 23 → 25 → 23* → 27
                 └→31
           23 → 29, 33, 37, 39, 41
           23 → 37* → 27* → 35

    lower: 19 → 17
           19 → 11 → 13, 15
           19 → 9 → 5
                  └→ 3* → 3 → 1* → 1

For the lower tree 13 and 15 have optimal floor 11; for every other lower terminal the floor is its own height. In particular 19→15 can have a faster nonminimum-order recipient (six vertices), which is not a terminal under this question. For 1,3,5 the fewest moves to a birth representative are simply 5,3,2 deletions respectively, including neutral deletions when required.

**The two lower dips really are forced at every order.** From either smallest 19 representative, in the band [13,19] a single strong six-core cannot enlarge, because every strong seven-core has at least 25 paths (Busch). A separate nontrivial component would multiply the current six-core count by at least three. Core deletions leave order five; a direct deletion from one of the two starting 19 boards has count at most 11. To remain in the band, first allow internal flips on the six-core. There are zero strong-six classes of H=13 and two each of H=15,17,19. Enumerating all flips on these six classes, the maximal H of a reducible exit is respectively 9,9,11 from H=15,17,19. One must also check deletions at nonstarting H=15 or17: their maximum deletion heights are 9 and 9 respectively (see replay). Thus no route in [13,19] can reach an order-five birth at either 13 or 15. The paths via 11 prove sharpness. The six configurations with 19,17,15 strong six are intrinsic/exhaustively checked, not an order-eight assumption. For short near-gap routes, excluding a shorter route with arbitrarily many vertices is justified by the roster bound: from order n to order m in k moves, peak order is at most floor((n+m+k)/2). This places any shorter competitor for targets 23–41 and all lower targets within order eight once the height bounds above are settled.

## Mirroring the gap: a real square that does not lift to a literal square

Use \(H\mapsto42-H\) only as a numerical pairing. Among the birth representatives, direct cross-pair moves include 6 edges at \(19\leftrightarrow23\), two additions at \(15\leftrightarrow27\), three additions at \(13\leftrightarrow29\), and five additions at \(9\leftrightarrow33\). There are no direct birth-class moves at \(17\leftrightarrow25\); lower 7 is missing while upper 35 exists only across its cap-37 detour. So there is no reflection isomorphism on the two route trees.

At \(19\leftrightarrow23\), the bipartite birth subgraph has two lower classes and four upper classes. In the exact ordered-partition canonical codes of the replay their neighborhoods are:
- 19 class 16218 meets 23 classes 16106, 24039, 30190;
- 19 class 28125 meets 23 classes 24285, 24039, 30190.

It is a four-cycle with two leaves. Start at canonical upper class 24039, with rows (8,9,3,52,7,23). The two lower neighbors are reached by flipping 12 and 34 respectively. Doing both of those commuting flips gives **15**, not the other 23 class. The two actual length-two routes to 23 class 30190 are:
- flip 12, then flip 23, ending at rows (8,13,9,48,7,23);
- flip 34, then flip 24, ending at rows (8,9,19,36,11,23).
These two literal boards are different; the unique isomorphism from the first to the second sends 1→4→2→1 and fixes 0,3,5. Thus the projected square returns with a nontrivial order-three relabeling. This explains why a height-only return map loses state even at the two nearest heights to 21.

## Reproducible optimization

Build unlabeled orders one through eight with exact ordered-partition refinement and individualization, and enumerate every legal move. Canonicalization is safe because moves transport by relabeling. For each side and each candidate cap/floor, breadth-first search from the fixed root in the induced band; for each target choose the first feasible band and then its least-distance birth representative, ties by code. Merge the optimal route prefixes into a trie. In general a cap-then-distance objective can require the same board in different history states; in these two concrete runs the resulting tries do not repeat any class. No uniform bounded-excursion or all-height Chan–Pak proof is claimed.
