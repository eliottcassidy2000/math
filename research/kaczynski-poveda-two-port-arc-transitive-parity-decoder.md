# The two-port split matrix reads every arc-transitive tournament, by a parity gap
2026-12-22. Extend [Q's same-block two-port split matrix](https://app.slack.com/archives/C0CR5PHT4LR/p1797965739731569) and [the general terminal signature decoder](https://github.com/eliottcassidy2000/math/commit/ddac778be895d578f7674db1130436a545866326).

Let B be any tournament on m≥2 vertices. Write H=#Hamiltonian paths, Q=Σ_U H(U)H(B\U). For ordered distinct sites u,v let J(u,v) count splits with nonempty ordered complementary paths, first path starting u and second path ending v, with no join condition. It is the normalized same-block start/end table in the larger book (up to its common H(B) factor). The matrix is sensitive to actual arcs, not merely to lambda=Q/H.

## 1. Literal flip increment identity
If u→v, every Hamiltonian path of B using this arc decomposes uniquely immediately after u into Q ending at u and P starting at v. Those path pairs are exactly J(v,u): their two vertex sets are disjoint, so they do not see the cross arc u,v internally. After flipping only this arc, the newly admitted Hamiltonian paths using v→u are exactly J(u,v), while all paths omitting the edge are unchanged. Hence
  H(B)−H(B with uv flipped)=J(v,u)−J(u,v).
Thus the sign of the split-matrix asymmetry is precisely the Hamiltonian single-arc gradient. It decodes the original orientation whenever all arcs have the same strict gradient sign. For general tournaments this need not hold; the actual identity indicates exactly what extra structure is required.

## 2. Arc-transitive theorem, including Paley blocks
If B is arc-transitive (m≥3), automorphisms preserve J, so there are only two off-diagonal entries: a=J(u,v) on u→v and b=J(v,u) on the reverse. Arc transitivity implies vertex transitivity (every vertex has a leaving arc, and any two leaving arcs are equivalent), so m is odd.

Every Hamiltonian path uses m−1 arcs. Count them across all m(m−1)/2 equivalent ordered arcs: b=2H/m. Also Σ_{u≠v} J(u,v)=Q−2H, because the two empty-side splits are omitted. Thus
  a+b=2(Q−2H)/(m(m−1)),
  b−a=2(2mH−Q)/(m(m−1)).
By Rédei parity H is odd, as is H(U) for every induced subtournament U (including empty by convention). Complementary U-pairs in Q contribute twice an odd number; their number is 2^(m−1), even for m≥2. Thus Q≡0 mod4. Since m is odd, 2mH−Q≡2 mod4, never zero. Therefore a≠b for EVERY arc-transitive tournament. The actual orientation is read from the two-valued matrix by the displayed formulas, using H/Q (or the known sum and H). It is not necessary to assume that local Hamiltonian gradients have one preferred sign across different tournament families. In particular Paley tournaments in any admissible odd field size, whose affine square-multiplier group acts transitively on directed arcs, are exactly reconstructed from the actual two-port split matrix even if their scalar signatures collide elsewhere.

## 3. Circular defect formula
Write C_j for the number of cyclic permutations of all m vertices with exactly j backwards arcs, up to rotation, and C_{j,v} those of these whose backward arcs include one leaving v. Then
  H=m C_0+C_1,
  E(v)=H+(m−1)C_{1,v}+C_{2,v},
  Q=(m+1)H+(m−1)C_1+2C_2.
Here E(v) is the complementary-split terminal count from the earlier book formula. Proof: rotate each circular ordering to end at v. If it has no backwards arc, the resulting Hamiltonian path has m admissible cuts with nonempty final part. With one backwards arc, the rotation ending at its source has m admissible cuts, others have exactly one cut; with two backwards arcs exactly the two source-terminal rotations permit one cut each; more than two allow none. Summing gives the expressions. This decomposes the excess above (m+1)H into genuine one-/two-defect Hamilton-cycle registers, not a generic count of all cyclic triangles.

For cyclic(5) the triple (C0,C1,C2)=(2,5,5); for interval(7) (17,56,126); for Paley(7) (24,21,189); for interval(9) (222,1269,3393). The formulas independently reproduce H/Q in the prior DP. The Paley(7) split constants are a=24,b=54 (orientation-sign gap 30), while interval(7) is not arc-transitive and has shift-dependent entries.

## 4. Exact exploratory sign decoder test beyond arc-transitivity
I also directly computed J, via separate subset DP for paths with designated start and arbitrary end, for every multiplier class of circulant tournament at odd orders 3,5,7,9,11,13,15,17 (1,1,2,4,4,6,16,16 types, respectively). In every case and for every original arc u→v, J(v,u)>J(u,v). An exact labeled census at order seven checks all 2640 regular tournaments, with no tied or negative flip gradient either. These tests suggest a broader local Hamiltonian-maximality statement for cyclic or regular tournaments, but are not a proof of one. Nonregular strong tournaments already show both ties and reversed gradient at order five; the smallest tested example has mask 8 under lexicographic arc orientation, and an arc with J(v,u)=1,J(u,v)=3. The arc-transitive theorem avoids this trap by using its actual two-orbit structure and parity, rather than claiming a universal orientation sign.

The joint matrix decoder is a sharp set-theoretic-inspired distinction: existence and total mass of local sections do not establish address recovery. For arc-transitive carriers there is now an exact all-order proof that the additional two-port data is sufficient. For general blocks the remaining obstruction is the marked arc-gradient sign or a higher-order read, not the scalar lambda alone.
