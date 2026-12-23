# Saturated coordinate in an essential Cartesian-grid hyperplane cover

2026-12-23. Inspired by [crypto-notes 218](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000218-cube-essential-cover-size) and [214](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000214-list-1-2-3-conjecture). The proof below of the saturated-coordinate theorem is independent of the permanent splitting theorem. Real affine hyperplanes only; not a result about finite-field covers.

## A saturated coordinate turns the cover into a labelled permutation cube

Let X = A × B_1 × ... × B_d, all sets finite subsets of R of cardinality at least two. Suppose m distinct affine hyperplanes cover X irredundantly, every coordinate occurs, and |A|=m. Then:

1. Every hyperplane involves the A-coordinate. Indeed some row involves it; take a private point of that row. Varying only A yields m-1 other points, each of which requires a different other row with nonzero A coefficient (a row independent of A cannot cover any of them without covering the private point). Thus every row can be solved for A: a = f_r(b), with affine f_r.
2. For every b in the remaining product, the m numbers f_r(b) are exactly the elements of A, with multiplicity one. This follows because all m points in the A fiber have to be covered, and each row covers at most one.
3. In particular, sum_r f_r and sum_r f_r^2 are constant. If |B_j|≥3, fixing the other coordinates gives a quadratic polynomial in b_j constant on at least three points. Its leading coefficient is the sum of squared slopes, so all slopes vanish. This violates essentiality. Thus every remaining coordinate is binary.
4. Affinely normalize those binary coordinates to {0,1}. Write f(b)=u+Σ_j b_j v_j in R^m. The first moment gives 1·v_j=0. The mixed second difference of the constant sum of squares gives 2 v_i·v_j=0 for i≠j. Each v_j is nonzero by essentiality. Consequently d≤m−1.
5. If d=m−1 the cube is full-dimensional in the constant-sum affine hyperplane. Its center c=u+½Σ v_j is orthogonal to each v_j, by taking a first difference of the squared norm in centered coordinates and averaging. Thus c=mean(A)·1. In particular the set A is centrally symmetric about its mean. This is a necessary but not asserted sufficient condition for arbitrary A.

This proves a local information constraint much stronger than merely counting variables: a saturated coordinate makes all other slots binary and forces orthogonal signed increments. In particular, two coordinates with exactly m≥3 values cannot coexist.

## Sharpness for every number of rows on an arithmetic progression

Take A={0,...,m−1}; any affine rescaling works. Start with an arbitrary full binary tree with m labelled leaves, recursively splitting the ordered leaf positions into consecutive nonempty blocks of sizes a,b. Each internal node contributes one independent bit. Switching that bit adds b to every label in its left block and subtracts a from every label in the right block (zero outside the node). Start from the increasing labels 0,...,m−1.

Inductively, the children's switches permute their own consecutive blocks. The parent's switch translates the entire left block to the upper a slots and the right block to the lower b slots, regardless of every other switch. Thus every one of the 2^(m−1) bit vectors gives a permutation of A. Every increment has zero sum and disjoint or nested supports. At nested supports the ancestor is constant on the descendant, so their inner product is zero. Distinct leaves define different affine functions (at b=0 their values differ).

The m graphs a=f_r(b) cover the entire grid A×{0,1}^(m−1); every point lies on exactly one, every row is indispensable, and every binary coordinate participates. Thus m is attained for every m, not just powers of two. This realizes full weighted reserve S=Σ(|B_i|−1)+(|A|−1)=2m−2.

## A sharp contrasting Sidon law

Suppose A has distinct unordered two-term sums, allowing repeated elements. Then a row cannot depend on two binary bits: its four values in a square would satisfy s00+s11=s10+s01, a nontrivial equality of unordered pairs if both slopes are nonzero. So the nonzero slope vectors have pairwise disjoint supports even before applying their orthogonality. Their zero sums require at least two positions each. Hence d≤floor(m/2). This is attained for every such set by pairing disjoint row positions and swapping the two labels in each pair with one binary bit, leaving any last singleton untouched.

The same m-way fiber therefore has exact maximum m−1 on an arithmetic progression, but only floor(m/2) for Sidon palettes. Cardinality alone cannot read the lost mixed-coordinate budget.

## Weighted staircase corollary (uses source 214's characteristic-zero counting criterion)

Let S be the total spare values Σ_i(|A_i|−1) on a finite real Cartesian grid. For any irredundant essential m-row cover, the source 214 criterion implies every cover contains a subfamily of k rows whose variables carry at most 2k−2 spare values. The freezing iteration of source 218 works verbatim with spare values rather than bits. For any proper nonempty chosen subfamily R, select a point not covered by R and freeze every variable in its support. Remaining rows cover the resulting product. Repeatedly find a crowded subfamily in that residual cover, adjoin it to R, and re-freeze at a point missed by the enlarged proper subfamily. This is legitimate by irredundancy of the original cover. Each added block of k rows brings at most 2k−2 new spare values. Thus, writing S(R) for the original support's spare-value count,
 S ≤ S(R)+2(m−|R|)−2.
Also S≤2m−2 (start with the first crowded set and iterate). At equality, every proper nonempty R must have S(R)≥2|R|; deleting any one row leaves all variable support, and duplicating every remaining row admits a matching onto ALL spare-value slots via Hall. Conversely the weighted bound alone does not prove any specific support admits a cover. This observation uses the source theorem as stated; no claim of independently proving its permanent-splitting step.

## Connections
The increment vectors are a literal weighted Haar tree, not just a similarity of pictures. The two-child split moves blocks without changing their internal permutations; this is the proper place for tournament ordered joins, Ferrers blocks and named chart seams. The Sidon contrast is exactly a no-additive-collision restriction on possible shared switches. Unlike scalar or pairwise readings, the full squared norm accounts for simultaneous switches and rules out all additional nonbinary axes. An affine cube of marked permutations is a finite integral chart; it does not establish absolute shtukas, Gilbreath or Chan–Pak.
