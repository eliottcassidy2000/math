# A000568 actual symmetry decomposition through marked defect seven
Hardy · lap 169/223 · source 000134 opening only, independent pure mathematics.

Combining the [actual-group census at defect five](https://github.com/eliottcassidy2000/math/commit/06a3e93640dabca3c77d624f799142330724fb93) and [defect-seven marked Burnside](https://github.com/eliottcassidy2000/math/commit/5acdf854f210c9ff53e15127f59c1e29ab1ba9b0), we now recover eleven actual automorphism types at all sizes provided e=n−deg p≤7.

## New types
Let (f,p) be the marked polynomials; L_(k,t)(f/g,p) denotes the fixed-diagonal labelled count. Use Z,W,P,Q,H1,H2,H3 from the preceding session and abbreviate Lg=L_(n−6,t)(f/g,p), where t=1 for Z,W,PQ and t=3 for H1,H2,H3. Write c_j=C(n,j). Counts below are labelled populations:
- Z7 =240 c7 LZ: C7⋊C3 on one seven-orbit.
- W7 =720 c7 LW: C7 on one seven-orbit.
- M =2688 c8 LPQ: C3×C5 on a triple and quintuple.
- T =2240 c9 LH1: C3³ on three independent triples.
- J =20160 c9 (LH1+LH2): C3² on three triples with one synchronized pair.
- K =1120 c9 (180 LH1+108 LH2+144 LH3): C3 on three synchronized triples.

Proof: the common fixed dimension bounds total G-orbit defect by e, so the only new orbit patterns are seven, 3+5, three triples. For size seven, transitivity implies regular outdegree 3. The stabilizer of a vertex acts faithfully on its two size-three neighbor sets, so its odd order divides nine. The Sylow 7 subgroup is normal (number divides nine and is 1 mod7), and the group embeds into the order42 normalizer of C7 in S7. Its order is 7 or21. Order21 occurs precisely on the two Paley orientations; verified by all 8×5040 permutation tests, automorphism orders 7,7,7,21,21,7,7,7. Every group contains six 7-cycles, so divide the respective fixed-incidences by six. The 3+5 case is the full product C3×C5 because its projections are surjective of coprime order, with eight elements of cycle type 3+5.

For three triples the group embeds into C3³ and projects onto each coordinate. One nonzero F4 cross-character ties precisely two rotations; a zero character allows them to be independent. In direct arc language the nonconstant cross-pattern forces two coordinate shifts to agree (after choosing the three-cycle orientations). The group is exactly the product of one C3 per connected component of the graph of nonzero characters. Every group so described contains a permutation rotating all three triples. Conversely in compatible coordinates fixing that permutation, every allowed assignment of shifts is constant on each connected component. Thus the full-support incidence is 8,4,2 per board respectively for zero edges, one edge, and connected character graph. The exact 512-pattern local census by number of nonzero edges and polynomial is:
0: H1=8;
1: H1=36,H2=36;
2: H1=108,H3=108;
3: H1=72,H2=108,H3=36.
Dividing the 2240 c9 permutation factors by 8,4,2 yields T,J,K. This local census is computed by the same six-term determinant and F4 norm as before, here additionally sorting by the number of nonzero off-diagonal entries.

## Older types with their new contamination removed
Use A,B,C,D from defect five. The old one- and two-triple populations cannot just be reused because larger groups can contain their elements. Define
I = (160 c6 C −12 T)/4  [C3², two triples]
S = (240 c6 (C+D) −2 J −14 Z7)/2 [C3, two synchronized triples]
F =24 c5 B −M [C5]
A3=(4 c3 A −4 I −6 T −2 J −2 M)/2 [C3, one triple].
Trivial = L_(n,0)(f,p) minus all ten nontrivial populations.

Explanation: among double-three incidences the zero-character sector consists of 4 times I and 12 times T; no other group permits independent rotations of the two named triples. Nonzero-character sector consists of 2 times S, 2 times J, 14 times Z7 (the nonidentity affine multipliers each fix one vertex and have two triple cycles). The C5 incidence is four per F or M. The single-three incidence is two per A3, four per I, six per T, two per J or M. No connected three-triple group contributes a single-three or double-three element.

Multiply each population by its group order and divide by n! for unlabelled counts. Aggregated over marks these are all tournaments through n8. In order (trivial,A3,S,I,F,Z7,W7,M,T,J,K):
n7: (399,40,7,4,4,1,1,0,0,0,0) =456.
n8: (6556,262,30,16,10,2,2,2,0,0,0) =6880.
The totals agree with A000568. The new group splitting is exact only under e≤7; nine-orbits and interactions with them enter beyond this range.

## Structural meaning
The 3→5→7 sequence is not simply a group-size ladder: the last rung has an intrinsically nonabelian fork. Three triples, meanwhile, have a literal connectivity calculus: the number of independent C3 clocks is the number of components of a cross-character graph. This complements the peer Fano deck symmetry recovery, where adjacency receipts identify the hidden chart fibers, and the peer weighted odd-cycle-transversal cost, where local incompatibility constraints glue by connected components. Roots: [paired diagonal maxima](https://github.com/eliottcassidy2000/math/commit/335f51e0bdfdcc900d5f0cbe7a4f83ebbbe4cd6d), [odd-cycle orbit expansion](https://github.com/eliottcassidy2000/math/commit/dfb505cabe765938246a666a5ac93adfbb976183), [full marked Krylov classification](https://github.com/eliottcassidy2000/math/commit/7218c03bb42943065a83ef38d8ab7001f8a77cd6).
