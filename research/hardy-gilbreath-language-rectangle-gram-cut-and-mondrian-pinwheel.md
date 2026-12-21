# A Gram cut test detects exact language splits beyond single vertices

[Kaczynski's dynamic factorization](https://github.com/eliottcassidy2000/math/blob/f4274594106a7bd766eb93ea14a3286310af884a/research/gilbreath-single-vertex-language-cut-exact-dynamic-factorization.md) uses a single live state as a certificate that the prefix and suffix languages split exactly. The logical criterion is that the prefix/suffix compatibility relation is a full rectangle, which is strictly more general. For unambiguous layered word graphs there is an exact small-matrix test for the full rectangle, without listing accepted words or determinizing the graph. For bounded ambiguity a synchronized-product version remains exact.

## Unambiguous case: two Grams and one scalar

Fix a cut with w vertices. For each label prefix u define P[u,i] as the number of paths with that prefix reaching cut vertex i. For each suffix v define S[i,v] as the corresponding count of suffix paths from i. Their product C=P S is the matrix of accepting path counts for joined words. If the full automaton is unambiguous, C is its binary compatibility matrix. Exclude the empty language. A nonzero binary matrix is a full rectangle on its nonzero rows and columns iff its rank is one: if rank one, all nonzero binary columns are identical. No inference about marginal independence is needed.

Compute the small matrices G=P^T P and H=S S^T. G[i,j] counts pairs of paths with the same prefix labels and respective endpoints i,j. It is calculated by dynamic programming on pairs of synchronized vertices, with each step matching the edge labels. H is the identical computation backwards from the end. Put T=G H. Then
```
tr(T) = sum(C[u,v]^2),
tr(T^2) = tr((C C^T)^2),
(tr(T)^2 - tr(T^2))/2 = sum of squared 2x2 minors of C.
```
The last identity follows from the singular values or the principal 2x2 minors of C C^T and Cauchy–Binet. Thus tr(T)>0 and tr(T)^2=tr(T^2) is an exact split test. All arithmetic is integer, including counts of parallel matched edges. One forward and one backward synchronized sweep give Gram data at every cut. Once a cut passes the test, the exact factors are projected prefix and suffix languages: use every viable cut vertex as an accepting endpoint on the left and as a starting endpoint on the right, and trim dead paths. Their projection graphs can be ambiguous even if the original graph was unambiguous, so check the ambiguity premise again before using the unambiguous test at their future cuts.

## A literal Mondrian split with five distinct states

Let the three prefix labels be r0,r1,r2 and the three suffix labels be c0,c1,c2. Use these five cut rectangles, one per live vertex:
```
{r0}       x {c0,c1}
{r0,r1}    x {c2}
{r2}       x {c1,c2}
{r1,r2}    x {c0}
{r1}       x {c1}
```
They partition the three-by-three board in the pinwheel pattern. No two states have the same incoming label set or the same outgoing label set. Thus local signature merging does not reduce the cut to one state, but its language is exactly the product. The synchronized trace check gives tr(T)=9 and tr(T²)=81. This is a genuine translation from a rectangle tiling to an unambiguous word graph: rectangles are cut states and cells are accepted words. It does not identify the geometry of arbitrary tournament or prime tapes with this nine-cell example.

## Ambiguity cap K: exact support without subset determinization

In a general graph C may have multiplicities. Rank one of C still suffices, since a nonnegative rank-one matrix has rectangular support. Rank greater than one no longer rejects a split, as shown by the count matrix ((2,1),(1,1)). If the number of accepting paths per word is at most a fixed K, let
```
F_K(x) = K! − product_(j=1..K) (j−x).
```
Then F_K(C) entrywise is K! times the binary support. Write F_K as a sum of powers with integer coefficients and zero constant term. For each power j, synchronize j copies of the path graph with equal labels. Its cut factorization gives the j-th entrywise power of C. Concatenate prefix matrices across powers and stack the corresponding suffix matrices with their signed polynomial coefficients. The resulting exact integer factorization is the desired scaled support. Apply the same Gram-scalar test to this factorization. The signed coefficients do not affect the Gram identity. Required synchronized products use at most 2K copies to compute the two Grams.

The ambiguity cap can itself be checked: compute the moments sum over full words of C(u,v)^j by j synchronized paths, for j through K+1, and combine them by the falling-factorial polynomial to get sum C(C(u,v),K+1). This sum of nonnegative integers is zero precisely when the cap holds. For K=1 this just tests number of ordered equal-word path pairs minus number of paths. For fixed K there is no need to list all accepted words, although the synchronized state space grows quickly with K. A large or unknown ambiguity cap can make the method more expensive than the original split test. In particular the absolute-difference image of an unambiguous input graph need not stay unambiguous.

Replayed the Gram defect formula and the K=2 support lift on 3,509 small matrix cases, and checked the pinwheel explicitly. This improves the exact *criterion* for marked language gluing; it has not been used to improve the two-anchor wheel cutoff or establish a prime-side height theorem.
