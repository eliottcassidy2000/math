# Two tournament staircases, perpendicular seams, and an exact matching fiber

2026-12-12. All tilings below have a **marked directed Hamiltonian spine**. There is an exact reconstruction statement on marked coordinates, not a multiplication of unmarked tournament isomorphism classes.

## 1. The two widths and the gluing equation

For an n×n binary matrix M, the two strict halves are independent. Put an upper entry M_(ij), i<j, at chord {i−1,j} of the spine 0,…,n; put the transposed lower entries on a second copy. These chords, with gaps at least two, are exactly the variable arcs of an order-(n+1) fixed-spine tiling. This proves the correspondence after deleting the reflexive diagonal.

For the weak halves put M_(ij), i≤j, at chord {i−1,j+1} of the spine 0,…,n+1. The new diagonal entries are exactly the n distance-two chords. The opposite weak half similarly uses transposed indices. The two copies agree on these n chords, and any such agreement gives exactly one square. Writing T_N for fixed-spine tilings, the precise chart is T_(n+2) ×_(binary n-word) T_(n+2): two tilings of order n+2 glued along a common boundary. It is not an encoding of all n² independent bits into one order-(n+2) fixed-spine tiling. These moving chords are separate from the [older +2 growth schemes](https://github.com/eliottcassidy2000/math/blob/2bbf803ab0d6b34de7174dab55843f682e391192/05-knowledge/results/session222_tiling_recursions_20261107/README.md), which preserve the Boolean coordinate count but can change Hamilton path counts differently.

For the perpendicular version reverse the column order: if J is the reversal permutation matrix, the shared word is the diagonal of MJ, namely the original anti-diagonal. The same chart theorem holds for the two halves of MJ, not for the unchanged two halves of M. Completing both recorded charts means coordinating that column change, not asserting a second tournament symmetry. The [old span/anti-diagonal study](https://github.com/eliottcassidy2000/math/blob/2bbf803ab0d6b34de7174dab55843f682e391192/07-reflections/the-half-tilings-extra-vertical-mirror-swaps-span-and-anti-diagonal-but-the-grid-is-coordinates-not-mirrors-opus-20260701.md) already separates perpendicular coordinate directions from actual isometries of one staircase; the present operation is on the square **before** extracting the halves.

## 2. Composition in the dictionary

A matrix is the weighted biadjacency table of a graph between two named banks. To stitch two tables, take pairs of legs with a common middle port, and sum their products: this is the fiber-product rule for weighted spans. It is associative before erasing coordinates; weighted directed walks give the entries. A twist of the common port identification inserts a permutation matrix P, giving APB. If only the coordinate chart is changed to anti-diagonal coordinates, `Phi(M)=MJ`, then
```
Phi(AB) = Phi(A) J Phi(B).
```
Thus harmless coordinate reversal and a genuinely changed gluing are distinguished by the extra J. In particular changing one gluing in an otherwise fixed network replaces AB by AJB. Over the integers the underlying contrast is
```
I−J = Σ_{i<n+1−i} (e_i−e_(n+1−i))(e_i−e_(n+1−i))^t.
```
Each summand is the Laplacian of one mirror pair. In the union of the two port matchings the pairs are alternating squares and the possible center is their common edge. If row and column names are both forgotten but the **two colored matchings** are retained, their compatible relabelings are simultaneous permutations commuting with J, namely independent flips and permutations of the mirror pairs and a fixed center if present. This supplies a literal finite Frobenius-style registration group of the form in the [registered seam result](https://github.com/eliottcassidy2000/math/blob/8d86c0b3c06c7da9ba9b2006c519574a756c2a1e/05-knowledge/results/ramanujan_tournament_frobenius_registered_seam_tensor_20261212.md). It does not amount to an absolute shtuka or prove that either marked chart descends to unmarked metagraph nodes.

## 3. Exact multiplication fibers for the perpendicular erasure

Use the fixed strict staircase matrix U_ij=1 for i<j and zero otherwise. Vary just the middle registration P over permutations. Form C=UPU, the marked arithmetic output. The [full output recovers P by mixed differences](https://github.com/eliottcassidy2000/math/blob/3748db87458c6cae5128798247e4ad9e3b6e8b03/05-knowledge/results/strict_staircase_tiling_seam_factorial_catalan_20261212.md); erasing the main output diagonal has a [linear-path Fibonacci fiber of maximum F_n](https://github.com/eliottcassidy2000/math/blob/8f84cbffa08459988a7b0f1e3b010b2307dac20c/05-knowledge/results/strict_staircase_diagonal_erasure_fibonacci_20261212.md). The perpendicular result differs in the seam variable and in the sharp index.

Let S⊆{1,…,n−1} index the erased cells (i,n+1−i). The last anti-diagonal cell (n,1) is already zero. Let R=PJ denote the reflected registration. Among its vertices keep just:
- fixed vertices of R;
- vertices in an adjacent two-cycle (i,i+1) of R **with i∈S**.

Freeze every row outside this kept set. On the kept vertices form the subgraph of the path 1—2—…—n with edge i—i+1 available exactly when i∈S and both endpoints are kept. Then the entire fiber is the set of all matchings of this path subgraph: a matched edge is a transposition of R on those two sites and every unmatched kept site is fixed. Consequently, if the components have ℓ_1,…,ℓ_t vertices, the fiber has size
```
∏_j F_(ℓ_j+1),       F_0=0, F_1=1.
```
More finely the generating polynomial by the number of variable swaps is the product of the path matching polynomials M_ℓ(z), with M_0=M_1=1 and M_ℓ=M_(ℓ−1)+z M_(ℓ−2). The conclusion holds over the integers **and unchanged modulo every m≥2**, on marked coordinates.

**Proof.** This multiplication is the cumulative sum on a product of two chains (one reversed). Subtracting two outputs and taking its Möbius inverse on the cell square gives the mixed corner difference. Set f_i=e_(i+1)−e_i. Directly U f_i=e_i and (e_(j−1)−e_j)^t U=e_j^t for the interior output coordinates i≤n−1, j≥2. The first column and last row always vanish. Output differences determine every difference of permutations: recovering the interior submatrix by the two differences, the zero row and column sums force the missing row and column. Thus if only erased anti-diagonal cells can differ, then
```
R−R′ = (P−P′)J = Σ_{i∈S} d_i f_i f_i^t,
```
where d_i is the difference at cell (i,n+1−i). This is a weighted path Laplacian, not just a bit count. Its off-diagonal entry at (i,i+1) is −d_i and cannot be hidden by cancellation from another edge.

Call an edge active if d_i is nonzero in the coefficient ring. A row changes exactly at vertices incident to active edges. On a changed row the old and new positions of its 1 both lie in that row's difference support (0 and 1 are distinct), so both images stay within the active path component, at that vertex or a neighbor. The old and new permutations restricted to this component must therefore consist of fixed points and adjacent transpositions: a longer permutation cycle without an off-path step would be a cycle in the path. All their transpositions use active edges, hence S. This argument uses no sign division or ordering of the coefficient ring. Conversely turning endpoints of one allowed adjacent edge from fixed points into a transposition, or undoing it, changes only its erased output coordinate because of the displayed local formula. Any two allowed path matchings are connected by first removing and then adding their dimers. This proves both directions and the same result in every residue ring.

**Sharp consequences.**
- With the entire perpendicular diagonal erased, the largest fiber is F_(n+1), attained when R is the identity or any disjoint set of adjacent swaps on all n sites. Full perpendicular erasure is strictly more ambiguous than full reflexive erasure for n≥3.
- Keep the readings off the reflexive diagonal **and** off the perpendicular diagonal. For even n the deletions are disjoint and this recovers P. For odd n≥3 one cell remains unobserved, at (c,c), c=(n+1)/2. Its possible loss is exactly one adjacent dimer at c—c+1 of the reflected middle matching, and the sharp largest fiber is two. The rest of the seam data is unchanged. At n=1 there is only the sole registration.
- If a sequence of observations erases an arbitrary subset of the anti-diagonal, its ambiguity breaks into independent path components with the above exact matching polynomial. This is a geometric dictionary for **what survives a partial product read**, not merely the cardinality of two input encoding sets.

These are marked output results. In the fully observed staircase example integer order can help restore forgotten outer labels; it is a separate question whether a partially masked table admits such a restoration without a named axis. A next test is the mixed-corner fiber for an arbitrary matching mask (not just the identity and reversal), where the single path Laplacian need no longer describe the interaction. A semilinear arithmetic comparison would also have to retain this integral identification across charts, rather than importing it from the equality of separately unmarked products.

[Exact replay](https://github.com/eliottcassidy2000/math/blob/688462de1521821132e8d4990329def47268f824/05-knowledge/results/replays/perpendicular_staircase_seam_fibers.mjs) checks all 46,233 registrations through n=8, the two-mask maximum, all subsets through n=6 and selected subsets above, over the integers and modulo 2,3,5 (1,028,084 registration/mask/ring cases). It compares the full predicted fiber-size formula against grouping by observed tables.
