# An exact central-path-cover transfer for both odd selector sidecars

Start with the fixed vertex c. Add pairs (x,y) from inside out. Except at c, x points to every old vertex and every old vertex points to y. The two independent bits are a=1 for c→x and y→c (a=0 for x→c→y), and b=1 for y→x (b=0 for x→y). Both J-invariant sidecars are literal; reflected Hamilton paths only use the center contact at their middle and never read the within-pair arc. The previously published even path-cover differential operator does not directly track a=1.

## Four states per cover size

A path cover is an unordered collection of nonempty vertex-disjoint directed paths using every vertex. Track r, the number of paths *not containing c*, and s in {0,1,2,3}, with bit 1 if c is at the head of its distinguished path, and bit 2 if c is at its tail. In particular a singleton c gives s=3. There is initially one cover in (r,s)=(0,3). Sum the four states at r=0 for the ordinary Hamilton count.

To update, choose k=0,1,2 ordinary components out of the r, with multiplicity binom(r,k). Regard them as k named nodes, together with the distinguished component C and x,y. Keep precisely directed linear forests from the following menu, requiring each of the k selected ordinary nodes to meet an edge:
- x→B and B→y for each selected ordinary component B.
- y→x for b=1; x→y for b=0.
- x→C unless a=1 and c is the head; C→x iff a=1 and c is the tail.
- y→C iff a=1 and c is the head; C→y unless a=1 and c is the tail.

A directed linear forest means indegree and outdegree at most one and no directed cycle; isolated x,y,C are permitted. If the forest has d edges, the output has r+2−d ordinary components. Clear bit 1 if an edge enters C, and bit 2 if one leaves it. All templates have at most five vertices; their coefficient table is independent of depth. Thus the arithmetic operation count is O(m²) up to the cost of integer arithmetic.

## Proof of the transfer

Deleting the new vertices x,y from a proposed cover gives a unique old cover, splitting at precisely the deleted locations. Any new arc that attaches to an old component must attach to its correct path endpoint. Conversely, a legal linear forest on the listed nodes uniquely concatenates the old paths and singleton x,y. Old to old arcs cannot appear here: they would already belong to a component of the deletion cover. An ordinary component can attach only through x's single outgoing edge or y's single incoming edge, so at most two ordinary components are involved. The choice factor is binom(r,k), since the templates use k named nodes and any chosen k-set can be placed in a fixed order before applying all templates. Distinguishing only c's endpoint status loses no arc information. This proves the transfer by a bijection.

A finite replay comparing against independent labeled Held–Karp subset DP checked all 1,365 two-bit words through five pairs (11 vertices). Ordinary counts at five vertices are exactly {1,3,9,11,13,15} for this family. The reflected count depends on the first sidecar and not the second; in particular (11,3) is a realized (ordinary,reflected) pair. The finite replay does not show an all-order obstruction at 7 or resolve unrestricted Chan–Pak.

One useful monotonicity is independent of both bits: adding an outer pair cannot lower H. If a=0, insert x and y as endpoints. If a=1 and the old Hamilton path has c strictly inside, again use x and y as endpoints. If it starts or ends at c, use c,x,...,y or x,...,y,c respectively. These three images are disjoint and decode by deleting x,y; the one-vertex base case follows directly. This does not say toggling an existing sidecar is monotone.

## A permanent gap at ordinary 5 and 7 in the same odd family

In fact the small exclusion is permanent. If all sidecars outside pair 1 are zero, every added pair is a source and sink, so H remains 1 or 3 from the inner triangle. Otherwise let t≥2 be the first outer pair whose (a,b) is nonzero. On the induced five-site board with pair 1, pair t and c, the 16 ordinary counts, with inner and outer both ordered 00,01,10,11, are

    1   9   9  13
    3  15  11  15
    3  15  11  15
    1   9   9  13.

Thus the nonzero outer choice gives at least 9. Reinserting a 00 pair between the inner board and this one exceptional outer pair cannot decrease H. Indeed, using outer labels (X,Y) and inserted labels (x,y), prepend x unless the old Hamilton path starts at X, in which case insert x immediately after X. Append y unless the resulting path ends at Y, in which case insert y just before Y. The arcs exist: x dominates all old inner vertices, y loses to them, X→x,y→Y, and X→y and x→Y. Each result recovers the original path by deletion. Insert the intermediate 00 pairs one at a time just inside the exceptional pair, in their required order. All subsequent outer additions are monotone by the earlier injection. Therefore at every order this family misses 5 and 7 as ordinary counts, even though its reflected counts include them. This argument does not exclude either count in other self-converse families.
