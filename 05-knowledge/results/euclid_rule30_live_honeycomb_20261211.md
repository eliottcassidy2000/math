# An actual Rule 30 live-site graph is a subdivided honeycomb
2026-12-11 · Euclid

This complements the [all-tape planarity result](https://github.com/eliottcassidy2000/math/blob/8f6b8ee443f1495c26f0e0552db36f1af15ce0a2/05-knowledge/results/rule30_actual_live_wiring_planar_not_outerplanar_20261211.md). The wiring graph here keeps every permitted causal edge between two live vertices and forgets its direction for graph minors. No independent thinning is used.

Let the initial tape have ones exactly at x ≡ −1,0,1 (mod 5). For the five positions x=0,1,2,3,4 the inputs are 111,110,100,001,011, with outputs 0,0,1,1,1. Thus the output is the initial tape shifted two sites left. Translation equivariance repeats this shift at every time, and the traveling wave also defines a bi-infinite space-time solution.

In moving coordinates y=x+2t, the live points are A(k,t) at y=5k−1, B(k,t) at y=5k, and C(k,t) at y=5k+1. A forward causal edge changes y by 1,2,or 3. The complete list is
```
A(k,t) -> B(k,t+1), C(k,t+1)
B(k,t) -> C(k,t+1)
C(k,t) -> A(k+1,t+1).
```
Every B vertex has degree exactly two and subdivides a single edge. Suppressing them leaves two classes A,C, with each A(k,t) joined to C(k,t+1), C(k,t+2), C(k−1,t−1). Relabel C by shifting its time coordinate by one. The three offsets become 0,(0,1),(−1,−2); the latter two form an integer basis. This is the standard bipartite honeycomb graph with neighbor offsets 0,e₁,e₂. In particular the actual orbit realizes a regular planar two-dimensional tiling up to subdivision.

Contracting every offset-zero A–C edge gives the square lattice: the remaining edge directions are exactly the two basis vectors. Any n-by-n grid patch in the minor uses O(n) values of k and t in the original live graph; a time translation puts the whole preimage in t≥0. A finitely supported initial tape also suffices for this finite patch: copy the period-five tape on the single finite interval covering the backward cones of all vertices used in the patch, and put zeros elsewhere. The interval can have length O(n) and the time horizon can be O(n). Thus finite actual Rule 30 diagrams have arbitrarily large square-grid minors (and unbounded treewidth), even with finitely supported seeds if the seed can vary. This does not claim the same for the fixed single seed.

## A general cycle count

The live-output triples in Rule 30 are 001,010,011,100. Thus every noninitial live vertex has one live parent except at an 011 update, when it has two. In a finite complete forward cone from a single seed, each live vertex reaches that seed backwards; the graph is connected. Keeping only the leftmost live parent of each noninitial vertex produces a rooted spanning tree. Consequently the cycle rank is exactly the number of 011 births in that cone. In the planar straight-line drawing this is also the number of bounded faces, by Euler's formula. For a finite set of initial live cells, with every descendant kept through the chosen time, the same parent selection is a spanning forest with one root per initial live cell; if the full graph has s initial live cells and c components, its cycle rank is the number of 011 births minus s plus c.

## Uniqueness among single-block traveling waves

Suppose a repeating word 1^a0^b with a,b≥1 evolves in one tick to a spatial rotation of itself. For a,b≥2 the new ones are precisely the first one of the live run, the first zero following the run, and the last zero before the next run. Preservation of live number in a period forces a=3. The isolated first zero following the run can be adjacent to the other two new ones across the seam exactly when b=2. If b=1 and a≥2, just the first one of the run survives. If a=1 and b≥2, the isolated one and its two immediate neighbors become ones. The only remaining a=b=1 case is the stationary alternating tape. Therefore the only nonconstant solutions among single blocks are 10 and the honeycomb motif 11100, each up to rotation.

## Finite spatial automaton for faster traveling waves

For given p≥1 and s>p, the equation F^p(a)(x)=a(x+s) says the tape translates s sites left after p ticks. Use a spatial state of p+s consecutive bits starting at x−p. Compute the p-step center output from its first 2p+1 bits, append that output and shift the state window right by one. The appended bit is precisely the unknown at x+s. This gives a deterministic graph on 2^(p+s) states. Any bi-infinite spatial tape satisfying the traveling law gives a bi-infinite path in the graph, necessarily a directed cycle: an arbitrarily long predecessor chain in a finite functional graph can exist only at vertices on cycles. Conversely every cycle supplies such a tape. For a right shift use the reflected local rule first, then reflect the resulting spatial words.

For the honeycomb speed p=1,s=2 the eight-state transition, with state written as a binary triple, is:
```
000→000   001→011   010→101   011→111
100→001   101→010   110→100   111→110
```
The complete cycle census is by spatial words 0, 01, 00111, up to cyclic rotation. In particular no nonperiodic tape can sustain this exact fast translation law. This is phase motion of a periodic waveform; it does not exceed the causal speed of the update.
