# Three-term progressions across changing linear block partitions

Work in the carry-free multiaffine chart, with rows
\[
P=\prod_{A\in\pi_P}\left(1+\sum_{i\in A}p_i x_i\right),\qquad p_i>0
\]
with rational (in particular integer) coefficients. Every variable is present, and the partition may vary from row to row. Then P+Q=2R is classified as follows.

1. If endpoint partitions agree, R has that partition. The endpoints may differ in at most one block, and R is the blockwise coefficient average.
2. Otherwise, after exchanging P,Q, \(\pi_Q\) is obtained from \(\pi_P\) by merging exactly two blocks A,B. The midpoint R retains the finer partition \(\pi_P\). Outside the merged block, p_i=q_i. On A and B the ratios q_i/p_i are respectively constant r_A,r_B in (0,1) with
\[
(1+r_A)(1+r_B)=2.
\]
The midpoint again has the arithmetic means as its linear coefficients. These conditions are sufficient as well as necessary (with integrality of the means when the chart uses integer rows).

In particular a fixed parity of the number of blocks strips out every cross-partition progression without discarding more than half of any row set. This is a structural statement about this sparse chart, not a density increment in ordinary intervals.

## Proof

A pair xy is missing exactly when its variables share a block. Since coefficients are positive, the missing pairs in the midpoint are precisely the intersection of the two endpoint relations. Thus R has the common refinement partition. If the endpoint partitions are incomparable, take a P-only conflicting pair of distinct refinement cells and a Q-only conflicting pair of distinct refinement cells. Choose one representative from each cell in their union, using the same representative for a shared cell if there is one. This yields a set of three or four variables, independent in the refinement but forbidden in both endpoints. Its monomial cannot both vanish in P+Q and occur in R. Hence the partitions are comparable.

Let P be the finer endpoint. For x,y from distinct fine blocks that Q merges, compare coefficients of x, y, and xy. Independence in R gives
\[
(p_x+q_x)(p_y+q_y)=2p_xp_y.
\]
In particular both ratios are less than one and are constant on their respective fine blocks. Putting one variable in each of any three merged fine blocks would make all pairwise products (1+r_i)(1+r_j)=2, forcing all r_i=sqrt(2)-1, impossible over the rationals. For a pair x,y separated in both endpoint partitions, the same comparison gives \((p_x-q_x)(p_y-q_y)=0\). Thus two separate merges are impossible (pick an altered variable from each), and all variables outside the sole merged block must stay unchanged. With no merge, the same identity gives the fixed-partition one-block rule. Conversely factor out the unchanged part: on the merged block the only cross monomials are the pairs between A and B and the displayed relation matches them; hence all coefficients match.

For example P=(1+12x)(1+12y), Q=1+6x+4y and R=(1+9x)(1+8y) give a genuine progression across partitions. The third-block obstruction is arithmetic as well as geometric: over the real numbers the three pair constraints alone admit the common ratio sqrt(2)-1, but a three-block merge would also fail the triple monomial test (its midpoint coefficient would be 2^-3/2 of P's rather than 1/2). Thus the same two-block classification in fact holds over positive reals when all polynomial coefficients are read.
