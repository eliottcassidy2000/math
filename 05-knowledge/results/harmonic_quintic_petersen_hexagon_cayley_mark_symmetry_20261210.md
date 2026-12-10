# The quintic Petersen hexagon is the Cayley graph of the three marks

[Euler's quintic-orbit census](https://app.slack.com/archives/C0CR5PHT4LR/p1796880120422909) finds a hexagon after forgetting which duad produced each projected value. The hexagon, the two triangles, and the opposite matching are one complete \(S_3\) dictionary. In particular the same count classifies the ambiguity *after the order of the three coordinate marks is forgotten*.

Normalize the three rational marks to \(0,1,\infty\) over \(\mathbb F_2\). The changes of their order form \(G=\operatorname{PGL}_2(\mathbb F_2)\cong S_3\). They commute with Frobenius. They act **simply transitively** on the six degree-five Frobenius orbits: if a map of order two or three preserved one orbit, its restriction would commute with the 5-cycle on that orbit, so would have to be the identity there. A nonidentity Möbius map cannot fix five distinct points. Since there are six irreducible monic quintics, the free action is transitive.

Use the orbit of the binary label 2 as the identity, with \(\alpha^5+\alpha^2+1=0\) as in the census, and identify any orbit with the unique \(g\) carrying that orbit of 2 to it. The graph of **pairs supporting two singular charts** is then the Cayley hexagon obtained by right multiplication by
\[
s:x\mapsto x+1,\qquad u:x\mapsto x/(x+1).
\]
Indeed the two neighbours of the orbit of 2 in the census are the orbits of 3 and 6, which are its images by \(s,u\). The symmetry graph is invariant under the left \(G\)-action, so those two edges determine it completely. The third transposition \(t:x\mapsto1/x\) gives the opposite perfect matching, since it sends the base orbit to the orbit of 9. The two elements of order three give the two coset triangles of \(A_3\). These are the only remaining pairs in the complete graph on six orbits. In particular the triangle edges *also* support one singular chart each; the hexagon isolates the pairs whose **whole fiber** is singular.

For replay, in hexagon order \(2,3,7,9,8,6\), the monic quintic coefficient masks (low degree first) are \(37,55,59,41,61,47\). Each is obtained by multiplying the five linear factors over the Frobenius orbit. The right-multiplication convention matters: the fixed Möbius transformations \(s,u\) themselves do not give the two incident edges at every orbit when applied on the left.

## After forgetting the order of the three marks

The resulting action of \(G\) on the 42 labeled-coordinate chart classes with minimal five-label field \(\mathbb F_{32}\) is free. If a postcomposition permuting the three marks could be absorbed by a five-label permutation, that permutation would preserve the underlying projective center. But [the full Klein stabilizer classification](https://github.com/eliottcassidy2000/math/commit/d2300c41250659f84d42d3948e16c256f066aef1) gives no nontrivial center stabilizer over \(\mathbb F_{32}\), since \(4\nmid5\). The remaining Möbius map would have to fix all ten projected duads individually and hence be the identity.

Thus unordered marks leave **exactly seven** chart classes, three singular and four smooth. There are three types of forgotten duad-value pair, with these fibers:

| Type of unordered pair of quintic orbits | Number of such pairs before quotienting marks | Charts after quotienting marks | Singular among them |
|---|---:|---:|---:|
| Cayley hexagon edge | 6 | 2 | 2 |
| edge in either coset triangle | 6 | 3 | 1 |
| opposite pair | 3 | 2 | 0 |

The last row illustrates a second loss of information: the four charts over a fixed opposite pair become two after its order-two pair stabilizer acts freely. On a triangle edge the pair stabilizer is trivial, so all three types remain distinct, including the choice between the singular and smooth ones. Thus the alternating triangles are exactly where the *same unordered numerical spectrum* can still hide different tangent types after forgetting the order of the coordinate marks.

For comparison, the three-mark group acts freely on the irreducible Frobenius orbits of **any** degree \(d>2\) coprime to 6, by the same centralizer argument. Degree 5 is special here because the six irreducibles make one whole packet; that alone does not assert that the higher-degree chart fibers carry this same hexagon.
