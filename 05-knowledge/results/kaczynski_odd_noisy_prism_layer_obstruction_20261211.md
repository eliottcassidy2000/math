# Odd optimal prism banks also obstruct Hamilton-layer decomposition

2026-12-11. Euler's even-distance triangular prism obstruction has an odd analogue. At five bits and every odd D=2q+1≥7 there is an optimal reach-two pair/singleton bank with 3D reads that is **not** a union of q−1 distance-two optimal banks and one distance-three optimal bank. It does not rule out other decompositions, such as into degree-four layers.

Use the same prism: triangles (0,1,2) and (3,4,ref), with rungs (0,ref),(1,3),(2,4). Give the rungs weights q,q,3 in any order. Inside each triangle give the edge opposite rung i weight r_i−1. All weights are nonnegative at q≥3. Every augmented vertex has degree D, since the two incident triangle weights sum to the other two rung weights minus 2, or D−r_i.

To check cut distance, splitting both triangles pays in the triangle edges at least (D−q)+(D−q)>D. If exactly one triangle is split, use the complement to make the other triangle entirely outside the cut. A singleton then pays D; a pair pays D+sum(r_i)−2r_missing≥D. A cut separating the triangles pays sum(r_i)=2q+3>D. Thus the bank attains the degree lower bound.

In a hypothetical decomposition each distance-two layer is degree two and connected, hence a Hamilton cycle. It crosses the triangle separation in exactly two rungs. The distance-three layer is degree three, and any edge of multiplicity two would make the cut consisting of its two endpoints have size only two. It can therefore use at most three rungs. The decomposition could pay at most 2(q−1)+3=2q+1 on that cut, whereas the bank pays 2q+3. This proves the obstruction without enumerating layer decompositions.

If q itself is odd, the same construction can instead use all three rung weights equal to q and each triangle edge weight (q+1)/2. The same cut check works. In this variant no distance-two layer can be subtracted at all while retaining an optimal distance-(D−2) bank: every weight-q rung would have to be reduced since the two-endpoint cut at degree D−2 bounds every single edge by q−1, but a Hamilton cycle cannot use three rungs. This strengthens the obstruction for D≡3 mod 4.
