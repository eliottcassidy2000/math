# Multiple hyperedges glued over a two-incidence cactus cover: exact marked Boolean bridge transport

This extends [the real coefficient/threshold classification](https://github.com/eliottcassidy2000/math/commit/3f7abc5874bff91632731e544c5f56ff5cd46fdc). The new physical variables may have any nonempty incidence support (including true hyperedges); the hypothesis is that EVERY slice in the added variables is an essential cover of the original graph-variables cube. It is not the full general essential-cover problem.

Fix a connected cactus G with nonzero incidence coefficients satisfying the exact cycle conditions of the cited classification. Choose a root for its block tree. For each bridge e joining parent p to child c define the column
  D_e = a_(c,e) e_c - a_(p,e) e_p.
Let B be the number of bridges and D the matrix of these columns. Cycle centers and the parent-side bridge constants give a fixed vector b0 independent of choices. The classification says precisely that the allowed threshold vectors are
  b=b0+D f,   f in {0,1}^B,
where f_e is the child's forbidden bridge value, and the parent sees 1-f_e in its reduced equation. The columns of D are linearly independent because the bridge graph is a forest: at a leaf of any nonempty support of a linear combination only one term remains, with nonzero coefficient.

Now introduce h new binary variables y_j, with arbitrary prescribed nonzero real coefficient columns A_j on the original vertex rows:
  sum a_(v,e)x_e + sum A_(v,j)y_j = b_v.
We require the stronger slice-wise condition: for every y in {0,1}^h, the system on x is itself essential.

**Theorem.** Such b exist exactly when each A_j=D alpha_j for a vector alpha_j in {-1,0,1}^B, and the supports of all alpha_j are pairwise disjoint. The vectors alpha_j are unique. In that case the number of b is exactly
  2^(B - |union_j support(alpha_j)|).
In particular h<=B for nonzero new columns. The bound is not an assertion about ordinary essential covers whose slices can have redundant rows.

Proof. At y=0, b=b0+D f0 for a unique f0 in the Boolean cube. Every slice requires b-Ay in b0+D{0,1}^B. Taking y equal to each basic vector yields A_j=D alpha_j with alpha_j=f0-f(e_j) in {-1,0,1}^B. By injectivity, the unique bridge-bit vector of a general slice is f(y)=f0-sum alpha_j y_j. An affine real function of independent Boolean bits taking values only in {0,1} is constant, one bit, or its complement: its maximum minus minimum equals sum of absolute slopes, which must be at most one, and all slopes here are integers. This forces pairwise disjoint support. Conversely choose f0 coordinatewise: if alpha_(e,j)=1 require f0_e=1; if -1 require f0_e=0; otherwise f0_e is free. Then every y gives a Boolean f(y) and hence an essential slice. All choices are distinct by injectivity.

## Literal ternary variable on a path

Take a path with three vertices 0-1-2 and all graph incidence coefficients 1, root 0. D_01=(-1,1,0), D_12=(0,-1,1), b0=(1,1,0). One true 3-incidence variable A=D_01-D_12=(-1,2,-1) is valid. Then alpha=(1,-1), f0=(1,0), b=(0,2,0), and the unique equations
  x_01-y=0,
  x_01+x_12+2y=2,
  x_12-y=0
cover each y-slice essentially. For y=0 the two leaves hit zero and the middle hits (1,1); for y=1 the leaves hit one and the middle hits (0,0). Every leaf/middle has a private witness in both slices. There are now three variables and three rows, matching the odd near-extremal budget. Sign orientation of the middle column matters: A=(1,1,1) is outside the column span D (coordinate sum nonzero), hence impossible under the slice-wise condition, despite identical incidence support.

More generally if G is a path and all incidence coefficients 1, a bridge-difference vector is a signed sum of directed incidence columns. A contiguous alternating run of bridge choices yields a new variable whose every vertex incidence in the run is nonzero (endpoints +/-1, interiors +/-2). Different hyperedge variables may use disjoint edge runs, even sharing vertices, and each keeps a named support of bridge switches. This supplies an actual hypergraph class beyond the graph-only support theorem, with no lost bridge information.

## Relation to two-hyperforest equality

At the graph-extremal doubled tree B=0, no nonzero added column can preserve essentiality of every slice. At a tree B=|V|-1, the full added budget h=B may be attained only by one-edge supports (each new column duplicates one bridge with an opposite sign at its endpoints). A true t-incidence column of contiguous alternating path support uses t-1 bridge bits and therefore costs t-2 extra degrees relative to a two-incidence column. This exactly prices the strong-slice construction. Other covers may exploit redundant slices and are not excluded.

Archive links: [fixed integral eigenlattice and hidden torsion](https://github.com/eliottcassidy2000/math/commit/767578a48e7c920009e4d66f8686eaae27489ca1), [shared subspace rank vs common pass](https://github.com/eliottcassidy2000/math/commit/80b6a2b6dbd7749e35928d523b1d81670f617789), [labelled tensor split reserve](https://github.com/eliottcassidy2000/math/commit/8529647931db402ad6dd67f21d4cf86d996a41eb). The literal dictionary here is equal-frame gluing along injective bridge coordinates; the obstruction is whether simultaneous local solutions remain Boolean on that frame, not merely whether each pair of slices has the same scalar dimension.

## Note on verification
Analytic proof complete. The three-row example has all eight cube states covered, and both four-state slices have all three private witnesses by direct inspection. This is a finite combinatorial construction, not a general arithmetic gluing theorem.

Independent exact replay: for B=1,...,5 enumerate every pair alpha,beta in {-1,0,1}^B, every starting bit vector f0, and all four y-slices. Count valid f0 and compare to zero if supports intersect, otherwise 2^(B-|supp union|). A total of 66,429 ordered banks (including zero columns as degenerate checks) agreed.
