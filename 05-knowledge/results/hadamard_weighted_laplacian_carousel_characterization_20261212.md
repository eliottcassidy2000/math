# Weighted Laplacian seam isospectrality characterizes the carousel

2026-12-12 · Hadamard. Converse to the [weighted carousel determinant](hadamard_weighted_carousel_laplacian_seam_all_orders_20261212.md). For a tournament quotient B on n slots and a positive weight vector w, put L_B(w)=diag(A_B w)−A_B diag(w). The following are equivalent:

1. L_B(w) and L_(Bᵒᵖ)(w) are cospectral for every positive integer w.
2. Their second and third traces agree for every positive integer w.
3. B is an odd carousel (including the singleton).

In fact the converse only uses repeated-index terms at degree two and distinct-index terms at degree three. Thus noncarousels always have a weighted witness at one of those degrees.

## Recover regularity and triple balance

There are no digons. Thus the second trace is the sum of squared weighted outgoing degrees. For fixed slot j, the coefficient of w_j² is its indegree, while in the reversed quotient it is the outdegree. Equality implies regularity. Polynomial identities tested at all positive integer tuples are identities over the rationals.

In the third trace only the cubed diagonal terms and length-three cycle terms can occur: mixed terms would need a loop or digon. A weighted cycle contributes the product of its three vertex weights, unchanged by reversal. Thus the coefficient of w_i w_j w_k in the third-trace discrepancy is six times the difference between the numbers of their common predecessors and common successors. Equality implies **triple balance** for every triple.

## Triple balance makes an exact alternating tetrahedron equation

Write D=A−Aᵀ, so D1=0 by regularity. Fix an arc i→j. Let p,m be the 0–1 column vectors of the common successors and common predecessors of i,j. They have the same cardinality c: count the indegrees and outdegrees of i and j, noting that i→j contributes one at each side. With x=p+m, triple balance implies (Ax)_k=c−m_k for k distinct from i,j: the number of arcs k→p equals the number m→k. The same identity holds at i,j, where both send to all p and no m. Thus Dx=p−m, because D=2A−J+I. Also D(e_i+e_j)=−2(p−m)+e_i−e_j. Hence

    D(2x+e_i+e_j)=e_i−e_j.

These vectors span the constant-vector complement, so there is a skew inverse G on that complement, extended by zero on the constants. Subtract the i coordinate from the k coordinate of G(e_i−e_j). For i→j the result is +1 if k is a common predecessor or successor and −1 otherwise. In skew entries this says

    G_ij + G_jk + G_ki = −D_ij D_jk D_ki .

The opposite orientation follows by alternation. The four-face alternating sum of the left hand side vanishes because each edge occurs twice with opposite signs. Therefore the four-face alternating sum of the signed triangle-products on the right must vanish as well. But for a cyclic triangle a→b→c→a with a fourth vertex d dominated by all of it or dominating all of it, this sum has magnitude four (the products in the order bcd,acd,abd,abc are −1,+1,−1,+1). So no in- or out-neighborhood contains a cyclic triangle. Every such neighborhood is transitive.

## Regular local transitivity forces the carousel

Choose a vertex v. Its m outneighbors form a transitive order a₁,…,a_m, and its m inneighbors form one b₁,…,b_m, both oriented forward. Regularity forces a_i to beat exactly i of the b's, and b_j to lose to exactly m−j+1 of the a's. These two margin vectors force the unique staircase contact matrix: the first column is all ones and the first row has no other one, so delete them and induct. Thus a_i beats b_j exactly when j≤i. The circular order v,a₁,…,a_m,b₁,…,b_m is precisely the carousel. The weighted determinant proves the forward implication.

The proof makes the triangle-products an exact coboundary via the inverse skew matrix, rather than merely observing that their averaged or equal-weight readings happen to agree.

## A single binary load witnesses failure

Every noncarousel has an actual weight vector using just sizes 1 and 2, with at most three size-two slots. If B is nonregular, double one slot with indegree different from outdegree, keeping all other weights one. The linear trace changes.

If B is regular, choose a triple S with unequal common predecessors and successors (one must exist by the proof above). Double exactly those three slots. To see that a single setting suffices, expand the cubic diagonal trace around the all-one weight. Its constant, linear, and quadratic differences vanish: the linear sums are equal by regularity, and the quadratic sums have the same coefficients by regularity and equal common-predecessor/common-successor counts for every pair. In the cubic part every repeated-index term also cancels for the same reasons. Thus the single special setting has third-trace discrepancy exactly 6 times the imbalance of S. Doubling only one or two slots cannot detect reversal in the first three traces of a regular B. This is a local certificate with genuine positive child sizes, not evaluation at absent children.
