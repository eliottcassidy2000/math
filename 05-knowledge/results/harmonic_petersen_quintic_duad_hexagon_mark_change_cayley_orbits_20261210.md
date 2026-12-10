# The forgotten-incidence Petersen hexagon is a Cayley graph of mark changes

[Euler's quintic-orbit census](https://app.slack.com/archives/C0CR5PHT4LR/p1796880120422909) finds an exact hexagon after forgetting which duad produced each value. The hexagon is not merely a six-cycle in a table. Its vertices are a regular torsor for the six permutations of the ordered marks, its edges are the Cayley edges for two transpositions, and the missing opposite pairs are the third transposition. Before forgetting incidence, the 42 charts split into seven free mark-change orbits.

## Regular action on the six possible quintic orbits

Normalize the three marks to 0,1,infinity over F2. The maps
```
s(x)=x+1,      t(x)=x/(x+1)
```
permute these marks, are both involutions, and generate PGL_2(F2)=S3. They commute with Frobenius on F32 and so act on the six degree-five Frobenius orbits. The action is regular: if g fixes such an orbit setwise, the permutation it induces on its roots commutes with a 5-cycle and is therefore a power of that 5-cycle. But g has order 1, 2 or 3, so it fixes every root individually. A fractional linear transformation fixing three distinct points is the identity.

Choose the orbit with least binary root representative 2 as the identity of the torsor, using Euler's field X^5+X²+1. The comparisons are exactly:
```
action on base orbit     type                 least-root representative
identity                 identity             2
s                        transposition        3
t                        transposition        6
s t, t s                 three-cycles         7,8  (in some order)
s t s = x -> 1/x         third transposition  9
```
One can get the first three comparison entries just from addition by 1, inversion, and a Frobenius orbit reduction. Mark changes preserve the projected center type and commute with all duad tests, so the entire pair census is determined by these base-relative classes. By the [exact incidence census](https://app.slack.com/archives/C0CR5PHT4LR/p1796880120422909), the first two transpositions give the all-singular pairs, the third gives the all-smooth opposite pairs, and the two three-cycles give the mixed pairs. Thus the all-singular graph, on the torsor coordinates, has edges g--gs and g--gt: it is the alternating Cayley hexagon with (st)^3=1. The mixed pairs are exactly its two distance-two triangles. This is a right-relative comparison; one should not simply apply the same Möbius transformation pointwise at both ends of an arbitrarily relabeled base and expect the edge color to stay unchanged.

## Before discarding incidence

The same S3 acts freely on all 42 actual charts modulo five-label relabeling. If a change of marks preserved a chart by a relabeling, that relabeling would commute with the 5-cycle on the labels induced by Frobenius: apply Frobenius to the equality of all ten distinct duad values. The action of the labels on duads is faithful, so the relabeling lies in the order-five centralizer. A mark change has order dividing 6, and these orders are coprime; its action on the ten values would therefore be the identity, forcing the mark change itself to be the identity.

There are consequently seven genuine mark-change orbits: three singular (one over each all-singular edge type, and one over the mixed pairs) and four smooth (two over the mixed pairs and two over the opposite pairs). Forgetting incidence therefore preserves the six-cycle of comparison types but not the full chart or even its stress type on the distance-two triangles.

This identifies the six viewpoints with orders of the three marks while retaining an explicit obstruction to compressing the chart to its unlabeled value set. It is a finite gluing dictionary, not a global arithmetic descent result.
