# Erdős #19: borrow the reflection at a neighbouring junction

The six-label, three-edge all-triple case needs no slack if the *shared* vertices may read the neighbouring edge. The private vertices still use ordinary reflection. This gives one chart for all mixed sizes (3,3,r) with r odd ≥3.

## The port rule

Give vertices distinct addresses in Z/n. Color every ordinary pair {u,v} by u+v mod n. For a vertex v in a larger edge E, the proposed color c(E) is legal against every ordinary pair at v if c(E)−v is v itself, or is a vertex joined to v by *any* larger edge. In either case the unique prospective ordinary pair of color c(E) is absent. The converse is exact if every remaining pair is an ordinary edge. This needs only the incidence lists at the vertex, not a reflection acting inside E. Larger edges must still receive distinct colors whenever they intersect.

## Consecutive chart for (3,3,2h+3)

Let h≥0. Use integer addresses 0 through 5+2h. Take
```
A = {0,1,2},                 color 2
B = {1,3+2h,4+2h},           color 4+2h
C = {0,4+2h,5+2h} ∪ [3,2+2h],   color 5+2h
```
The interval is empty at h=0. Junctions are 1, 4+2h, and 0; all are distinct and no other vertex is shared.

A is exactly reflected. On B, 1 and 3+2h pair internally, while the junction 4+2h pairs with 0 using C. On C, 0 pairs with 5+2h and the added block is reflected internally, while 4+2h pairs with 1 using B. Thus two missing internal mates of the same junction are supplied by the other chart, without using a new address. All three colors are distinct mod every ambient n≥6+2h, because they lie in a single range of span less than n. Translating a chart adds twice the address shift to its colors and preserves the rule.

Consequently any disjoint union of such mixed-size loose triangles, arbitrary ordinary 2-edges compatible with linearity, and isolated vertices has an n-edge-coloring with no address slack. Give each larger-edge component a consecutive interval and use the same global sum coloring on ordinary pairs. Colors of disjoint larger edges may repeat; they are not in conflict. This also makes these charts compatible with other no-slack local constructions using the same ordinary-pair rule. It is not a result for general overlapping larger-edge components.

## Direct checks

Verified all local color conflicts including all remaining ordinary pairs for h from 0 through 12 at four ambient orders, and a packed mixed-size instance with arbitrary intercomponent ordinary pairs (in fact, with all allowed ordinary pairs).
