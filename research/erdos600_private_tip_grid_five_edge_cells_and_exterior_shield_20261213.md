# Private-tip grids: a five-edge cell repair and an economical exterior shield

Read the [high-codegree marked grid proof](https://github.com/eliottcassidy2000/math/commit/7d5ea6c1ff87923e3b5db4646de1e3ec9fb6dc7d) and [charge-the-old-edge atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/2b7d7977a5e3c9cc453eeae8e4b0ce522bd1cffa). The former forces a marked biclique with distinct tips, not a bare one. The following gives an explicit repair in a marked cell, and shows exactly why exterior assumptions cannot be discarded on the strength of the induced pattern alone.

## Spend five edges on a clean 2×2 cell

In a bare h×b private-tip grid, each cross edge between independent shores A and B is supported by one tip, and the tips are mutually independent. On the four tips in a 2×2 rectangle insert the perimeter (two row edges, two column edges) and either diagonal. Each old tip-to-shore arm gains one page. Each perimeter edge has two pages: one shore vertex and one internal tip. The diagonal has its two tip pages. The old A–B edges retain their original pages. Thus this is a valid five-edge cap-two repair, and inserting the other diagonal would produce a third page at each perimeter edge. Independent partitions into disjoint row pairs and column pairs give a gain of 5 floor(h/2) floor(b/2) on the bare grid.

There is a weaker guard for the four-edge perimeter repair on a cell whose tips were originally independent. The condition is: each of the four proposed edges has at most one common neighbor outside the four cell tips and the marked shores, and for a fixed tip such witnesses on its two proposed edges are different if both exist. In an ambient marked grid, other grid tips are included in this exterior test. This is necessary and sufficient when there are no other edits. The shore witness already supplies one page; the possible exterior witness adds one more. Each old exterior edge from a tip is charged once exactly when the witnesses are distinct. No new triangle uses two inserted perimeter edges, as their other endpoints are tips diagonally opposite and originally nonadjacent. For the five-edge move all five proposed edges must instead have no old exterior common neighbor, since their two pages are already accounted for. Apply these tests before packing otherwise disjoint rectangles.

## Economical shielding proves the exterior guard is a real assumption

Conversely fix k≥1. There is a one-page superhost containing the same bare h×b grid as an induced subgraph in which every nonedge inside the marked grid has at least k+2 old common neighbors. Any cap-two edit that inserts an edge inside the grid must therefore delete at least k old edges, regardless of what other insertions it makes. This is a scoped obstruction, not a hypothesis about actual extremizers.

To construct it, cover the grid's nonedges by independent vertex sets S. Include the whole of A, the whole of B, and the whole tip set. For the missing A–tip edges encode the row indices in binary: for each coordinate and choice of bit value v, take all A vertices with bit v together with all tips whose row has the opposite bit. This set is independent and any missing A–tip pair lies in one such set. Use the same construction for B versus tip columns. This covers all nonedges, and the sum of sizes of these sets is exactly
```
h+b+hb+(h+hb) ceil(log2 h)+(b+hb) ceil(log2 b)
```
if empty sets and their zero costs are allowed.

For every S add k+2 fresh vertices w adjacent to all S, and for each incidence (w,x), x in S, a fresh tip adjacent just to w and x. Each new arm is now in its own triangle. There is no unintended triangle because S was independent, the w vertices are independent, and the new private tips have no other edges. The old marked edges keep their pages. Each marked nonedge has its k+2 witnesses from one covering S alone, and one deletion can remove at most one two-step witness of that particular prospective edge. The number of added vertices is O((k+2)hb(1+log h+log b)) for h,b≥2.

For the actual Erdős #600 question one must now use a condition external to the marked induced grid: e.g. show that many clean cell guards coexist, or find a repair that repurposes high exterior witness sets. The forced grid shape alone does not provide either condition.
