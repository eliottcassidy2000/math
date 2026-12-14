# Erdős #600: same-order cap-two gain also at order twenty

**Finite-order result.** Every cap-one graph on 4 through 20 vertices admits a graph on the same number of vertices with strictly more edges and with one or two triangles on every edge. This extends the [order-19 result](https://github.com/eliottcassidy2000/each-problem/blob/b2657d66f8228ff07dc6074c1e615a5370cedf3a/erdos-600/exterior-page-graph-and-degree-eight-insertion-obstruction.md). It does not assert an asymptotic gap for Erdős #600.

Use the preceding exterior-page construction. In a graph blocking single insertion every nonedge with a common neighbor has codegree at least three. A vertex of degree ≥10 already forces order ≥21 by the exterior-page edge bound. All degrees are even (each neighborhood is a matching). It remains to rule out a degree-eight vertex v when maximum degree is eight and the order is 20. Its four link pairs have exactly eleven vertices outside the closed neighborhood.

## Low contact columns force full rows

Write t_x for the number of link neighbors of an exterior vertex. Each x meets at most one end per pair; and xv is a nonedge of codegree t_x, so t_x is 0,3, or 4. Call the t=4 vertices full, the t=3 vertices incomplete. The exterior page graph J has degree t_x, each edge marked by the unique common link contact, and each link contact class matched internally.

Each individual link vertex has even exterior contact count at most six (its other two neighbors are v and its mate). It also has at least four exterior contacts: across the three other link pairs it needs twelve incidences, twice for each of the six possible other contacts, and any one exterior contact supplies at most three. Call a contact of degree four low and one of degree six high, in exterior counts. A low contact can meet only full exterior vertices, and has each of the six cross-pair counts exactly twice. Both ends of a link pair cannot be high, since their exterior contact classes are disjoint and there are only eleven exterior vertices.

If e is the number of high contacts, and F,I count full and incomplete vertices, then 4F+3I=32+2e, F+I≤11, and 0≤e≤4. An incomplete vertex uses exclusively high contacts.

- If e≤2, I=0. The only possible cases are F=8 or 9. If e=4 and I=0, F=10. In each of these cases all J-edges are full–full; the required 2F edges exceed the four-cube bound floor(F log₂(F)/2) in the preceding proof.
- If e=3, the possibilities are (F,I)=(8,2) and (5,6). The first needs at least (4·8−3·2)/2=13 full–full edges, above the cube bound 12. In the second all six incomplete vertices use all three high contacts, leaving no full vertex on any of those ends. The opposite low contact in such a pair then has five exterior contacts instead of four.
- If e=4, the only remaining possibility is (F,I)=(7,4).

## The last contact array fails a matching, not a count

In the last case mark a high contact as bit 1 and its mate as 0. For each coordinate, four of the seven full words use 0 and three use 1. For any two coordinates each cross-pair involving a low end has exactly two common exterior vertices, both full. Hence 00,01,10 each occur twice among the full words, and 11 occurs once. This keeps the rows indexed by actual exterior vertices, as opposed to forgetting multiplicities in a binary chart (the [marked matrix atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) separates those two reads).

Let w be the weight of a full word. Over the seven words, Σw=12 and Σbinom(w,2)=6. Consequently
```
Σ (w−1)(w−2)/2 = 6−12+7 = 1.
```
The summand is one for weights 0 or 3, zero for weights 1 or 2, and three for weight 4. There is exactly one exceptional word, of weight 0 or 3, and no weight-4 word. If it has weight zero, every other word has weight two, since their weights sum to 12. But a partner of the zero word in any of its low-contact matchings must have weight three: outside that coordinate its bits must be complementary, to give the page edge exactly one common contact. If the exceptional word has weight three, it has a unique low coordinate and its partner in that low matching must be the zero word, again absent. Both cases contradict the matching.

Thus all order-20 single-insertion obstructions have maximum degree at most six. Apply the [degree-six classification and explicit repairs](https://github.com/eliottcassidy2000/each-problem/blob/b06eb30a29eb59e9ff62ad3a2485ab76e31b0f84/erdos-600/cap-one-degree-six-doily-insertion-obstruction.md) to gain edges via the doily, triangle, or isolated-vertex repairs. No finite graph census is needed for the new step.
