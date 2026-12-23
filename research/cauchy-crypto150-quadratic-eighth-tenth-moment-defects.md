# Random binary quadratic fields: exact eighth and tenth moments; block-diagonal rectangles

Cycle 000150 (191/223). Read [source README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000150-depth-three-lower-bound) and the actual opening of tex/quadratic.tex on moments as orthogonality of column vectors. The following treats the affine quadratic ensemble including independent constant and linear coefficients, explicitly different from the paper's homogeneous block ensemble. No circuit lower bound is claimed.

Let q be a uniformly random multilinear polynomial of degree at most two on F_2^n, and let eps_x=(-1)^q(x). For a nonempty subset T of distinct points, E product_(x in T) eps_x is one iff T annihilates every polynomial of degree <=2 under summation mod 2, and zero otherwise, by coefficient independence.

## Exact small relation geometry

There are no such nonempty relations of size below 8, the relations of size 8 are exactly affine three-flats, and there are no relations of size 10.

Proof: let m=|T|, let h be its affine span dimension. Evaluate the constant function and all coordinate linear functions on the m points as rows of a matrix. Their row span C has dimension h+1 (the rank of augmented affine columns). All pairwise dot products vanish, including self-pairings, by the relation condition on degree-two polynomials. Hence C is self-orthogonal, h+1<=m/2. Also m<=2^h since the points are distinct. The constant test forces m even. These inequalities exclude m=2,4,6; at m=8 they force h=3, filling the entire affine three-flat. Conversely a complete affine three-flat sums every degree<=2 polynomial to zero, since each square-free monomial misses at least one free coordinate. At m=10, the inequalities force h=4. Its complement of size six within the affine four-flat also annihilates all degree<=2 polynomials (the entire affine four-flat does), contradicting the previous exclusion. This elementary proof gives the first gap in the relation spectrum without a code weight-distribution theorem.

## Exact weighted moment corrections

For any finite A subset F_2^n and real weights w_x, put Z=sum_(x in A) w_x eps_x. Let Z_0 be the same weighted sum with independent fair signs. In a moment expansion only the set of points with odd multiplicities matters. All moments through seven equal the independent model, and odd moments vanish (constant coefficient symmetry). The first two possible even corrections are exactly

    E Z^8 - E Z_0^8 = 8! sum_(F subset A affine 3-flat) prod_(x in F) w_x,

    E Z^10 - E Z_0^10 =
      10! sum_(F subset A affine 3-flat) (prod_(x in F) w_x)
          * [ (1/6) sum_(x in F) w_x² + (1/2) sum_(x in A\F) w_x² ].

Indeed an eighth-moment nonindependent contribution must use eight distinct points forming F. In the tenth moment its odd support still must be F, since ten-point relations do not exist. The remaining two occurrences are either both on a point in F (multiplicity three, factor 1/3!) or both outside (multiplicity two, factor 1/2!). This counts all terms without overlaps. With unit weights and M=|A|, the corrections are 8! N_3(A) and 10!(M/2-8/3) N_3(A), where N_3(A) counts affine three-flats contained in A. Thus both moments read a single geometric statistic; neither requires a higher-dimensional correlation count yet.

For M>=8, there is also a simple sharp cube-count bound when M is a power of two:

    N_3(A) <= M(M-1)(M-2)(M-4)/1344.

Each affine three-flat has 8*7*6*4=1344 ordered affine-independent quadruples; choose the first three points of A and their plane P. If P is not contained in A they contribute no quadruple to a contained flat. If P is contained, at most M-4 possible fourth points remain. Equality for a power-of-two M>=8 occurs exactly at affine subspaces: every ordered triple must contribute maximally, forcing closure under x+y+z and hence affine closure. Conversely the subspace achieves equality. This is a structural equality statement for the first nonindependent moment.

## The earlier defect caused by separated blocks

Now use independent random degree-two fields on B coordinate blocks and add their polynomial outputs. At four distinct tuple points, a relation occurs iff each block projection has even multiplicity for every projected value; the preceding minimum-size theorem forbids a nonempty odd support of size <=4 in that block. Each block therefore has all four equal, or identifies them by one of the three possible pairings, with complementary pair values distinct. Distinct global points require at least two different pairings across the nonconstant blocks. For two blocks, the geometric defect is exactly a rectangle (with opposite pairings). On any arbitrary subset of the Cartesian domain this is an exact test for the fourth moment correction: sum the products of four weights over these compatible distinct quadruples.

For a full product A=A_1×...×A_B, with M_i=|A_i| and M=prod M_i, unit weights, the fourth moment of the sign sum is

    prod_i (3 M_i² - 2 M_i),

instead of the independent 3M²-2M. The difference counts exactly the ordered distinct relation quadruples just classified. In contrast the undivided field has no fourth moment correction. At sizes <=7 any block relation likewise requires even multiplicities in every block. At size eight a new option appears: the odd-support projection can itself be an affine three-flat. This isolates the finite information lost by the block-diagonal coefficient restriction; it does not estimate the general large moments in the source.

## Exact small census

For n=1,2,3,4 enumerate all 65,808 nonempty point subsets across these dimensions, XOR their constant, linear and quadratic features. There are no relations for n=1,2, one eight-point relation at n=3, and exactly 30 eight-point relations plus the unique whole sixteen-point relation at n=4. No ten-point relation. The proof covers all dimensions and arbitrary A.

## Archive links

* [June S1 Reed–Muller tiling-cube blue code and digit ladder](https://github.com/eliottcassidy2000/math/commit/3c3a18ed2781b76446a3ef83ba88103252eec476) uses affine-flat XOR annihilation to read Hamilton-count digit degree. Here the exact first relation support is a three-flat, giving its independent moment coefficient.
* [March S28 moment hierarchy for forward-arc counts](https://github.com/eliottcassidy2000/math/commit/1e67cb4b5ee62b8df9eb0026dd120e36d284b73b) relates permutation moments to cycle contributions. Our random quadratic model instead has no relations up to seven, then reads affine cube count twice; it concerns a different ensemble from tournament Hamilton paths.
* [Graph-pattern fourth moment vertex-cut dictionary](https://github.com/eliottcassidy2000/abstract-structures/commit/1f503e193290b5636c054a5643fdbde779ace033) counts compatible replica partitions. The separated block variant above gives an explicit first pairing defect versus the full quadratic field's eight-point defect.
* [Peer sparse-character precision and registration](https://github.com/eliottcassidy2000/math/commit/c52d4974f79c2abee2510bd0090583dea9d86383) identifies minimum support by Reed–Muller via p-adic divisibility. Our equality uses the elementary self-orthogonal row-space proof in the binary two-degree case, and adds a missing weight-ten exclusion to read the next moment.

Possible application to arithmetic tensor geometry: the first moment at which two carriers differ separates full quadratic coupling from a blockwise local bank, even when every lower one-point reading is uniform. This does not prove the polynomial hierarchy conjecture, Gilbreath, or an open Erdős problem.
