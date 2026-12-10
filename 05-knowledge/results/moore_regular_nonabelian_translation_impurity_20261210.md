# Nonabelian translation still costs impurity in the Moore SDP

2026-12-10. Extends [Shannon's abelian Fourier estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1796932441646849). Use the rooted size-3250 board with a root, 57 immediate neighbors, and 57 branches of 56 exterior vertices each. Each diagonal exterior branch block is zero, as two vertices in one branch share their parent and hence cannot be adjacent. Require both Moore projectors positive semidefinite, with adjacency entries in [0,1] and diagonal zero.

**Theorem.** For every *common regular group action* on the 56 column labels, abelian or not, the raw impurity satisfies
```
sum_(i,j) A_ij (1−A_ij) ≥ 576.
```
If the group has no degree-seven irreducible complex representation, the bound is at least 882. For abelian groups it is 2970. These are lower bounds, not claims of attainability for feasible boards.

## Charge each representation before recombining

Write J for the all-ones matrix and P=(A+8I−65J/3250)/15. We have
0≤P≤I, and the companion is I−J/3250−P. As in the original projector
test, A has row sum 57 and
```
sum_(i,j) A_ij(1−A_ij) = 225 tr(P(I−P)).
```
Let G have order 56 and act regularly on the columns in every exterior branch, fixing the root and immediate neighbors. On a nontrivial irreducible representation of dimension d, the isotypic part is V_d tensor C^(57d). By equivariance A acts there as I_d tensor B_d. Each exterior diagonal branch block of A is zero, so tr B_d=0. The all-ones term also vanishes, hence the multiplicity-space projector M_d=(B_d+8I)/15 has trace 152d/5. This is the space where integrality must be tested, not its d-fold sum.

For any positive contraction of trace t, the sum of λ(1−λ) over its eigenvalues is at least {t}(1−{t}). One proof is to maximize the sum of squares at fixed trace by transferring mass from one fractional eigenvalue into another until at most one remains fractional. Apply it separately to every M_d, then multiply by its repetition d. Thus each nontrivial irrep costs at least 225d·{2d/5}(1−{2d/5}). This does not assume that the trivial sector is clean.

## Exact degree accounting

An irreducible complex character degree divides the group order: for a character χ of degree d, the central character values |C|χ(c)/d are algebraic integers (they are eigenvalues of integral class sums in the regular module), and |G|/d is their sum against χ(c⁻¹) by character orthogonality. It is a rational algebraic integer. Together with the sum of degree squares, this restricts d to 1,2,4,7. Their respective impurity charges (for a nontrivial irrep) are 54,72,216,252.

Let a be the number of one-dimensional characters; it divides 56.
If degree seven occurs, it occurs once, leaving squares that sum to 7.
The alternatives are a=7 or a=3 with one degree two. The latter is impossible by divisibility, so the impurity is at least 6·54+252=576. The degree list is not vacuous: the affine group of F_8 has seven linear characters and one of degree seven, induced from an additive character. This is a representation profile, not a feasible low-impurity witness.

If degree seven is absent, then a∈{4,8,28,56} since a divides 56 and
56−a is divisible by four. With a fixed, the cheapest degree profile
uses as many fours as the equation 4b+16c=56−a allows, since a four
costs 216 versus 288 for four twos. The four resulting floors are
882, 1026, 1890, 2970 respectively (some profiles need not be realized
by groups). This proves the bounds.

## Interpretation and the Boolean boundary

A nonabelian block can absorb several residue costs at once. It cannot erase
all of them here because no character degree is divisible by five. This
explains both why regular translations remain impossible for a Boolean board
and why the abelian constant cannot just be copied to the nonabelian case.

There is also an elementary exact statement independent of a regular column
model: in a hypothetical degree-57 Moore graph the action of a vertex
stabilizer on its 57 neighbors is faithful. If an automorphism fixes the
closed neighborhood pointwise, its fixed subgraph has no triangles or
squares and any nonadjacent pair has its unique common neighbor fixed.
For a fixed subgraph with adjacency B and local degree matrix D this gives
B²+B=J+D−I. Commuting with B makes degrees equal on every nonedge.
If degrees differ, vertices in different degree classes all meet; triangle
and square exclusion force a star. If degrees agree, one full-degree vertex
forces every fixed vertex to have full degree, hence the whole graph is fixed.
Thus any nonidentity automorphism fixing the neighborhood fixes only that
star. The same holds for every nonidentity power. It follows that an
element of order t acts in cycles of length t in each exterior branch, with
t dividing 56. Every nontrivial t-th root mode then has dimension 3192/t
and trace of A zero by the zero branch blocks. The Moore eigenvalues 7 and
−8 would force 8(3192/t)/15 to be integral, impossible since 5 divides
neither 3192 nor t. This is a short proof within the fixed-point framework
of [Makhnev and Paduchikh](https://www.mathnet.ru/php/archive.phtml?jrnid=al&option_lang=eng&paperid=212&wshow=paper),
not an exclusion of automorphisms permuting the immediate neighbors.

None of the fractional bounds implies nonexistence of the unrestricted
Moore graph. In particular the mean 576/3192 from the weakest bound is
below the available uniform rounding cutoff.

## Turning the fractional bound into an edit-distance certificate

[Euler's contemporaneous averaging argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796932500961479)
works without commutativity. For an actual Boolean Moore board A, its
regular G-average remains feasible and has impurity equal to the squared
Frobenius distance from A. Orthogonal projection gives at least 288
undirected changed edges from any invariant Boolean template (441 if no
degree-seven irrep).

For a comparison to a translation *matching* bank, each off-branch
matching decomposes into 56 offset counts n_s using the centralizer of a
regular action (the opposite regular action). Its averaged block has
entries n_s/56; no abelian character argument is needed for this part.
If k=56−max n_s matches disagree with the closest right translation,
the ordered impurity of that block and its transpose is at most
2[2k−(k²+k)/56] ≤ (109/28)k for k≥2, while k=1 is impossible for two
permutations. Thus even the best translation matching bank needs at least
ceil(576·28/109)=148 matching-edge replacements; with no degree-seven
irrep it needs at least ceil(882·28/109)=227. These are nonabelian
edit-distance guarantees for a hypothetical actual Moore graph.
