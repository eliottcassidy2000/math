# Closed UNWEIGHTED enumeration of sharp pairwise-forest families, for arbitrary alphabets

Cauchy's [pairwise forest capacity theorem](https://github.com/eliottcassidy2000/math/commit/a9ad324dcaeb6db4d90694053152fd57d51cef46) and Fermat's concurrent colored-tree/weighted enumeration (seminar 1798033201.026119) admit an explicit unweighted count. All alphabet symbols are fixed and named. Let q_i>=1, r_i=q_i−1, d=#coordinates, and n=1+sum r_i.

**Theorem.** The number of distinct n-word families whose every pairwise projection is a forest is exactly
 N(q_1,...,q_d)=n^(d−2) prod_i q_i (n−q_i+1)^(q_i−2).
For d binary coordinates this is 2^d(d+1)^(d−2); for d=2 it is q_1^(q_2−1)q_2^(q_1−1). Singleton coordinates cancel out of the formula. The count is unweighted; a large fiber clique does not contribute multiple times due to its internal spanning trees.

## 1. Exact combinatorial species

Choose spanning trees in all one-coordinate fibers. By Cauchy's fiber-forest argument the i-colored edges project bijectively onto a forest on A_i, and sharpness of the total family and every deletion projection implies this forest is a tree. A simple cycle in the chosen word graph would project to a nonempty even subgraph in at least one coordinate tree, since each selected coordinate edge appears only once. Impossible. There are exactly sum(q_i−1)=n−1 selected edges, so the chosen word graph is a spanning tree.

The full one-coordinate adjacency graph is therefore a block tree of cliques, each clique a one-coordinate fiber. Indeed replacing the chosen spanning tree of each fiber by its full clique does not create any other block (the clique subtrees share at most one vertex, and only their tree paths connect them). Every incident block has a different coordinate color because two fibers of one coordinate cannot share a word.

Conversely take a colored block tree of cliques, with incident blocks distinct in color. Choose a tree inside every block to get a global spanning tree. Contract all edges except color i; the remaining components are independent of chosen internal spanning trees because each block is monochromatic and connected. With total color-i block excess sum(|B|−1)=r_i, there are q_i components, to which the named alphabet symbols can be bijectively assigned. Each vertex then has a distinct full word: a nontrivial tree path changes the component in at least one of its edge colors. The words projecting to a pair i,j correspond exactly to contracting all other colors, giving a tree with r_i+r_j+1 vertices. The bipartite projection graph on actual named symbols is therefore connected with q_i+q_j−1 edges and is a tree. The coordinate fibers are precisely the original colored blocks or singleton vertices: paths with only color i lie inside one block because distinct adjacent blocks cannot share that color. Thus the construction is a bijection, up to the unlabeled vertex identifications. It also proves why the correct unweighted enumeration must count whole blocks, not spanning trees selected within them.

## 2. Exponential generating functions with named color budget

Use z for labeled vertices and x_i for the excess of an i-colored clique (its number of children when oriented away from a root). Let F be the EGF of rooted colored block trees, and F_i the rooted version where color i is unavailable at the root (because its parent block already has that color).

At a root each available color j can have either no block or a single block of that color with any positive number of unordered child vertices, each carrying a rooted tree of type F_j. This contributes exp(x_j F_j). Hence
 F=z exp(sum_j x_j F_j),
 F_i=z exp(sum_(j≠i) x_j F_j).
Set y_i=x_i F_i and w_i=z x_i:
 y_i=w_i exp(sum_(j≠i)y_j), F=z exp(sum y_i).

Let C_r be coefficient [z^n prod x_i^r_i] F (n=1+sum r_i). Equivalently [w^r] exp(sum y_i). Labeled rooted block trees contribute with the EGF denominator n!; assigning named coordinate components gives product q_i! choices. Every distinct family has n! vertex labelings and n possible roots, so
 number of families = C_r * prod q_i! / n.
This is exact even with symmetric unlabeled trees: on labeled trees the coordinate assignment makes every vertex word distinct.

## 3. Closed coefficient evaluation

Formal multivariate Lagrange inversion for y_i=w_i phi_i(y), phi_i=exp(sum_(j≠i)y_j), gives the coefficient
 [y^r] exp(sum y_i) prod phi_i(y)^r_i det(I − D),
 D_ij=y_j for i≠j and 0 on diagonal.
(The formula follows by formal residue change of variables w_i=y_i/phi_i; the logarithmic derivative gives the displayed determinant.) Here
 det(I−D)=prod_i(1+y_i) [1−sum_i y_i/(1+y_i)]
by the rank-one determinant identity.

The exponential factor is exp(sum_i (n−r_i)y_i). Put E_i=(n−r_i)^r_i/r_i!, and D_i=r_i E_i/(n−r_i), with D_i=0 when r_i=0. The coefficient associated to (1+y_i) is E_i+D_i=n E_i/(n−r_i), whereas for the selected summand y_i it is D_i. Therefore the multivariate coefficient factors as
 C_r=prod_i(E_i+D_i) [1−sum_i D_i/(E_i+D_i)]
     =prod_i(E_i+D_i) [1−sum_i r_i/n]
     =(1/n)prod_i [n (n−r_i)^(r_i−1)/r_i!].
Multiplying by prod q_i!/n and substituting r_i=q_i−1 proves the theorem.

Complementary weighted identity from Fermat: if one weights each family by prod_B |B|^(|B|−2), counting each internal fiber spanning tree, the result is n^(n−2) multinomial(n−1;r_i) prod q_i!/n!. The two counts agree on binary coordinates and generally differ; the present formula supplies the missing canonical unweighted count.

Exact full-alphabet subset enumeration at sharp size, testing all pair projections by union-find:
| alphabets | sharp n | exact count |
|---|---:|---:|
|2,2,2|4|32|
|2,2,3|5|180|
|2,3,3|6|1728|
|2,2,2,2|5|400|
|2,2,4|6|864|
|3,3,3|7|23625|
All match the closed formula. Last row enumerates 27 choose 7 possible families, not only equality trees prefiltered by a conjectural shape.

## 4. Archive crosswalk

- [1,1,1,5 tournament physical fibers](https://github.com/eliottcassidy2000/math/commit/2f0a56be28606eaa711593c91053536cd378d63c): a weighting by internal spanning trees counts presentations rather than canonical families; the rooted-block EGF separates the two exactly.
- [Median coordinate lift](https://github.com/eliottcassidy2000/math/commit/db2a67ab4ea9a043ba125227785e8f7d393ca291) and [Fano named projections](https://github.com/eliottcassidy2000/abstract-structures/commit/ebe586b1673e91fb3c247b83e354f51267a9dfc3): the graph is a tree of cliques, giving a specific lossless recursion from its colors, not a claim for arbitrary pair projections.
- [Intrinsic 1200-line spectral recovery](hadamard-five-modular-shell-rank-seven-association-eigenmatrix-20261223.md) is the complementary high-symmetry case; here the capacity equality forces the overlap graph to be tree-like instead of an association scheme.
- [Marked split Smith conductor](hadamard-split-two-shore-smith-order-all-precision-aut-count-20261223.md): same named overlaps can have different numbers of physical presentations; enumeration must count the actual object rather than the unseen chart multiplicity.

This is a finite combinatorial classification and exact census, not a proof of arbitrary disjunctive prediction bounds, PH separation, or the Chan–Pak conjecture.
