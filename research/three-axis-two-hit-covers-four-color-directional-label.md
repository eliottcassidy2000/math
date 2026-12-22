# Three-axis two-hit prime covers admit four disjoint-read layers

A finite family of congruence classes with common period supported on at most three primes and point multiplicity at most two has a 4-colorable overlap graph. Thus 4 layers always suffice even though the actual induced pentagon covers show 2 layers need not. Both 19- and 21-guard period-360 witnesses have chromatic number exactly 3. Whether four is ever required in the three-axis model is not asserted.

## Directional coloring

Under CRT write a class as a product of three nonempty balls, each belonging to a laminar family of prime-power residue classes. Pairwise overlap of boxes implies common overlap: along each axis the coordinate balls form a nested chain. Thus the graph is triangle-free. If box A is contained in another box B, then A is a leaf: another neighbor would overlap B and form a triangle. This also handles identical boxes if physically labeled twice. Remove these leaves for the proof and color them back at the end.

For an edge in the remaining antichain, each coordinate exhibits containment in one or both directions, and there is a strict increase and a strict decrease. Orient the edge so that its source-to-target relation shrinks in exactly one coordinate and grows weakly in the other two. If one coordinate is equal, both orientations can be used with different tags. More formally, a tagged arrow A—i→B exists if B_i ⊆ A_i and A_l ⊆ B_l for l≠i; one inclusion in each sign is strict by antichain. At least one such arrow exists for every edge.

A vertex cannot have outgoing arrows with two different tags i,j. Their recipients would overlap each other: on axis i the recipient shrinking there is inside A_i, which lies inside the other recipient's ball; on axis j the reverse holds; on the third axis both recipients contain A's ball. This would form a triangle. Give sinks color 0 and every other vertex its unique outgoing tag, 1,2,3. If A—i→B then B cannot also have color i: an arrow B—i→C would imply A—i→C by transitive coordinate containments, forming a triangle. Every edge is therefore properly colored. Insert the removed leaves using any color distinct from their only neighbor.

## Exact witness colorings

For [the 19 guards](two-hit-prime-cover-period-360-induced-pentagon.md), keeping the listed order, a 3-color vector is
0,1,2,0,1,0,1,1,0,2,0,0,0,0,0,0,0,0,1.
For [Hardy's 21 guards](https://app.slack.com/archives/C0CR5PHT4LR/p1797942388192689) in the listed order it is
0,1,2,0,1,0,1,1,0,1,1,1,0,0,0,0,1,0,0,0,0.
Directly test edges by the gcd-of-orders congruence. Each has the induced pentagon, so these are optimal for the two displayed graphs. The general four-color argument uses axiswise laminarity, a stronger condition than arbitrary three-dimensional boxes.

This is a structural layer upper bound, not a new least-period or least-coefficient theorem.
