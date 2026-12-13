# A circuit-lift bank works in every transverse quotient dimension

Extend the [sharp odd-dimensional bank](https://github.com/eliottcassidy2000/math/commit/966e0e76a8f221e9175170b8fc475d27804cff9f) to **every d>=2**, including even d. Here the baseline quotient has colors F₂^d, with the same number of named rows above each color. An edited covector is transverse and nonzero, so locally it acts as a nonzero linear form on color differences. A fixed bank must recover the unchanged board or one edit (location and form). The same bank below detects every nonempty set of at most two distinct edits.

For fixed d and q rows the optimum is
```
                     d(d+1) q/(2d+1)+O_d(1).
```
If the number of rows above each color is a multiple of 2d+1, it equals the displayed leading term exactly. No assumption on kernel coordinates is made.

## Uniform packet from a Latin circuit

Take a binary circuit C=(c_0,...,c_d) in F₂^d, for instance a basis followed by its sum. It has unique relation all-ones, and deleting any vector leaves a basis. Use d+1 low vertex types i in Z/(d+1), and d high types j=0,...,d−1. Give each type one row of every quotient color x. For each i,j and every x, query the edge
```
               low(i,x) -- high(j, x+c_(i+j mod d+1)).
```
There are (2d+1)2^d distinct rows and d(d+1)2^d edges. The queried graph has low degree d and high degree d+1. At a low vertex, the direction labels as j varies are all but one point of C, a basis. At a high vertex all d+1 points of C occur, so its star responses have even parity and identify its form. Thus a changed singleton edge response cannot collide between two low vertices (they are never adjacent), and a high vertex cannot give a singleton. Any two or more changed edges identify their unique common center. This proves full single-edit recovery and, equivalently, excludes cancellation of two distinct edits (the two signatures would have to coincide).

The crucial point for even d is to lift through color translations **separately on each type edge**, not to ask one fixed color set of d+1 low vertices to form a translated circuit at several high vertices. The Latin array makes each column a circuit and each row a basis simultaneously.

Tile by complete packets. For bounded leftovers, one copy of each color can use the Cayley probes with direction set C (put an undirected edge for each shift by a circuit vector), with d+1 neighbors per vertex and even signatures. This handles any remainder less than 2d+1 copies of the color space.

## Lower bound

Every queried star must span F₂^d, so degrees are at least d; a degree-d star then can isolate *each* of its edges by some edit. Two adjacent degree-d vertices would both be able to produce the same singleton response, so they are independent. If there are a low-degree vertices, the degree sum is at least (d+1)q−a, and also at least 2da because each edge incident to a low-degree vertex is counted against a high-degree endpoint. The maximum of the two is minimized at a=(d+1)q/(2d+1). Dividing by two gives the asserted lower bound. The same reasoning applies to detection of up to two edits.

This is an edge-query construction for a known optimal partition. It does not replace scalar half-cost reconstruction with an unknown partition.
