# The 2L Lipschitz constant for the section is sharp

The [distance-to-pins construction](./hadamard_section_distance_to_pins_20261212.md) makes the hidden part of a continuous section 2L-Lipschitz in sup norm, L the hidden implication height. No uniform improvement of its coefficient is possible, even with only three binary visible coordinates, two hidden chains, and a single hidden conflict.

Take visible variables (x,w,y), with y→w and conflict(x,w). The visible legal cube complex is the three-edge path
```
100 — 000 — 010 — 011.
```
Take hidden chains a_L→…→a_1 and b_L→…→b_1, with conflict(a_1,b_1). Add cross clauses x→a_L and y→b_L. At every visible vertex the incident star reads at most one of these two positive requests. All four stars therefore pass. The hidden cube complex is itself a path of length 2L: the chain of nonempty a-prefixes, then the empty state, then the chain of nonempty b-prefixes. There is no hidden square, since any two separate coordinates on one chain cannot vary freely together, and no nonzero a-prefix can coexist with a nonzero b-prefix.

Now look at the single central visible edge 000–010. Continuity at 000 forces the left hidden value to be the full a-chain, since on the outer edge 100–000 a positive fractional x can only occur in a cube with a_L identically one. Similarly continuity through 011–010 forces the full b-chain at 010. Thus along the central edge the hidden output must visit, in succession, the 2L+1 marked vertices of its path. Pick ordered visit times; any consecutive pair has ambient sup distance one. If K is a Lipschitz constant on this one visible unit segment, summing the 2L inequalities gives 2L≤K. The bound is attained by walking steadily along the hidden path on the central edge and using the forced constant on each outer edge.

Without conflicts the same setup with the single a-chain and cross pin y conflicting with a_1 (while x→a_L) forces traversal of L hidden edges, not 2L. More generally if there are no hidden conflicts, the distance-to-pins compiler may spread the rank ramps over the entire unit interval and attains L. Here the visible-to-hidden negative pin is not an internal hidden conflict. The factor two in the general result is precisely the extra excursion through the common zero state between incompatible branches.
