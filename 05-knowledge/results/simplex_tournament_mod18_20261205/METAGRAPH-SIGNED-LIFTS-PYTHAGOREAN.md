# Pythagorean handedness and the signed-lift superclass of metagraphs

Uses [the even/odd frame law](FOUR-CLOCK-ORIENTATION-GAUGE.md), [the reflected tiling matrices](TWO-STAIRCASES-LINE-ALGEBRA.md), and the ordinary theory of [graph 2-lifts](https://doi.org/10.1007/s00493-006-0023-9). Here the nodes are the unlabelled tournament classes of the fixed-Hamiltonian-path tilings, and a line joins a pair of complementary tilings.

## 1. Two useful, different parity analogies

Give a frame move g the sign ε(g)=+1 if even, −1 if odd. Realize its handedness by leaving u alone and changing v to ε(g)v. For coprime positive u>v of opposite parity,
```
(u+i ε(g)v)^2 = (u²−v²)+i ε(g)2uv,
|(u+i ε(g)v)^2| = u²+v².
```
The odd leg (u²−v²) is a fixed reading, and the even leg (2uv) is the sign-carrying reading. The hypotenuse records the common magnitude. An odd frame does not switch the two legs or turn an even leg odd. The analogy is that the two readings respond differently to a change of frame. Interchanging u and v is another operation, flipping the sign of the difference leg and leaving the product leg unchanged. Dropping the relative sign preserves length while forgetting the handedness.

Below, the metagraph gives an actual pair of transfer channels: a parallel/crossed interface has matrix [[p,q],[q,p]], whose fixed and sign-changing readings are p+q and p−q. This is a linear, different construction; p and q need not be primitive Euclid parameters. It is exactly why merged line counts retain the sum but cannot recover the signed channel.

## 2. An exact larger class, not an embedding based on node counts alone

On the fixed-path tiling cube, τ reflects the chord positions and φ complements every chord bit. They commute. τ fixes the chord joining the ends of the spine for n≥3, so τφ fixes **no** tiling: the end chord would have to complement itself. A blue line is a φ-pair fixed pointwise by τ. All other lines are black. A black line can be carried to itself only if τ swaps its two presentations, which would make them fixed by τφ. Thus there are **no fixed black lines**, even when the endpoint classes are equal or converse-related. Black lines always occur in genuine two-line orbits.

Forget actual tournament isomorphism, but retain a finite presentation set with commuting involutions τ,φ, φ free, τφ free; and a node assignment equivariant for τ with an arbitrary node-converse involution. This defines a superclass that even allows the same fixed-path tiling cube, provided its presentation-to-node assignment is no longer required to be true tournament isomorphism. Its exact construction is:

- A merged node is either single (self-converse) or double (a converse pair).
- Blue lines can touch only single nodes. Take any finite blue multigraph there, allowing loops.
- Store one reduced black edge per orbit of two actual black lines. It can join any merged nodes.
- A black orbit incident to a double node uses its two shores once each per incidence; one incident to a single node uses that node twice. If both endpoints are double, mark the orbit parallel or crossed. For a loop at a double node, parallel produces one loop on each shore, crossed produces two shore-to-shore edges.

This data is sufficient: for every blue line make two presentation endpoints interchanged by φ and fixed by τ. For each reduced black edge make four endpoints, connect φ within each of two lines and use τ to exchange the two lines, assigning them to shores by the given sign. All conditions hold. The representation is necessary by decomposing action orbits. To use the actual coordinate cube of order n choose the numbers of blue lines and reduced black edges to match its orbit census: (2^{Ω−1}) and ((2^m−2^Ω)/4), where (m=(n−1)(n−2)/2) and (Ω=⌊(n−1)^2/4⌋). A bijection of involution orbits then transports the abstract node assignment; it need not be a true tournament quotient.

Let b(v) count blue half-edges and d(v) reduced black half-edges at a merged node, with loops contributing twice. The merged number of presentations is exactly b(v)+2d(v). For a double node b=0 and each shore has d(v) presentations. The true tournament class has odd load by Rédei and odd automorphism order (paths are free under automorphisms), so in the true graph b(v) is odd for a single node and d(v) is odd for a double node. These are extra constraints, not sufficient for tournament realizability.

## 3. How much arrangement does the count lose?

The reduced black graph on double nodes is a signed two-lift. Changing the arbitrary name of a shore toggles its incident nonloop signs; loops retain their signs. With all reduced edge-orbits individually marked, the sign product along each independent cycle is a complete invariant under shore renaming. Choose a spanning forest, name the shores so every forest edge is parallel, and then the remaining signs are read by their fundamental cycles. Thus if this graph has v vertices, e edges and c components (including isolated vertices), the same reduced arrangement and all the node loads admit exactly (2^{e-v+c}) inequivalent marked lifts. Loops and parallel edges count in this formula. If we also forget edge marks, further identifications can occur.

This quantifies the possible failure in both directions. Given the signed arrangement the counts follow. Given even the full reduced arrangement, the lost information is a cycle-sign space, not a free bit on each vertex. The odd under-converse part of the original adjacency operator lives only on double nodes and is the signed adjacency of this lift. At a double loop count diagonal adjacency by incidences (ordinary loops count twice); parallel and crossed loops then contribute +2 and −2 to the signed block. The even part of the operator is determined by the unsigned reduced data and the single/double sizes (normalizing a double-fiber unit vector by √2). Nothing about this count presumes every signed lift comes from a tournament.

## 4. What the real boards do, and one arithmetic trace of their arrangements

Fixed-path enumeration at orders 3 through 7 gives:
```
order  classes  double merged nodes  reduced black edges with both ends double  mixed-sign endpoint pairs
 3         2              0                            0                                0
 4         4              1                            0                                0
 5        12              2                            0                                0
 6        56             22                          157                               20
 7       456            184                         5104                              376
```
Mixed-sign pairs include loops. In the lex bit convention (0→1→... is fixed; chord bits are backward arcs ordered by smaller endpoint then by larger), name a class by its least tiling bit mask and a double node by the lesser class name. At order six double nodes 12 and 46 have one parallel and three crossed reduced edges under these names; the complement pairs are (12,1011) versus (77,946), (99,924), (310,713). A signed triangle on double nodes 2,9,24 has crossed edges supplied by complement pairs (3,1020), (18,1005), (83,940); its sign is negative. Traversing it returns on the opposite shore. This is an actual arrangement, not a hypothetical nontrivial signing.

Replay: for each unclassified mask, enumerate its directed spanning paths; translate each path order to its chord mask. These form its class. Apply index reversal combined with converse (chord positions only reflect) to find the opposite class. Run through complement pairs once and retain one per mirror orbit. Each pair of double endpoints records whether the corresponding two canonical class choices agree on shore. This procedure includes loops and uses no unlabeled graph heuristics.

A separate necessary rule retains more than class degree counts. If a fixed spine starts at a and ends at z, write s(v) for the original score (outdegree). Complementing its free chords is full reversal followed by restoring the spine, so the new score vector is
```
s'= (n−1)1 − s + e_a − e_z.
```
Interior spine corrections cancel. The endpoint score pair (x,y)=(s(a),s(z)) transforms to (n−x,n−2−y); reflection instead takes it to (n−1−y,n−1−x). Counting paths by the scores of their two endpoints and dividing by the automorphism-group order gives the exact supply of those marked endpoint presentations at each node. Therefore one can reject any proposed line without compatible endpoint supplies, even if all unmarked colored degrees agree. An especially short support filter uses cyclic triangle counts: C3(complement)−C3(original)=s(a)−s(z)−1, from the squared score norm or the transitive-triangle identity. This pins a proposed change to a concrete endpoint imbalance. These filters are necessary, not a reconstruction theorem for the true orientation quotient.
