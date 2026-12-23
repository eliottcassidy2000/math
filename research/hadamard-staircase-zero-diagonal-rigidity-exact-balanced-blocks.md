# Exact zero-diagonal staircase rigidity and the balanced-block classifier

23 December 2026, pure mathematics pass 157. Inspiration: [note 157 README, rigid matrices with an NP oracle](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000157-rigid-matrices-np-oracle/README.md), only the general mathematical notion of sparse entry changes versus rank. The source's oracle construction and formalization are not verified here.

Let U_n be the adjacency matrix of the ordered transitive tournament, with ones strictly above the diagonal and zeros elsewhere, over any field. Changes to entries need not preserve the tournament law, but the diagonal stays zero. For 0<=r<=n-1, write n=(r+1)b+s with 0<=s<r+1.

**Theorem.** The minimum number of entry changes making rank at most r equals

    R(n,r)=(r+1-s) binom(b,2)+s binom(b+1,2).

Moreover every extremizer is obtained by partitioning the ordered vertices into r+1 consecutive blocks of sizes b and b+1, deleting all upper-triangular entries within each block, and making no other changes. Thus there are exactly binom(r+1,s) minimizers, over every field.

**Proof, lower bound.** Put an undirected edge uv in the edit graph when either of the two entries (u,v),(v,u) has been altered. An independent set of t vertices gives an unchanged principal staircase U_t, whose rank is t-1 over every field, so the independence number is at most r+1. Turán's theorem applied to the complement gives at least R(n,r) edit-graph edges, hence at least as many entry changes.

**Upper bound.** After the consecutive balanced block deletions all rows in each block agree and the last block rows are zero. Selecting one vertex per block gives U_(r+1), so the rank is precisely r. The stated number of edits suffices.

**Equality.** Turán equality forces the edit graph to be a disjoint union of r+1 balanced cliques; exactly one entry per within-clique pair was changed. We show cliques must be consecutive intervals, and entries must be deleted rather than introduced below the diagonal. Choose any pair u<w in one clique and a single vertex from every other clique. The resulting principal matrix has size k=r+2 and differs from U_k in only one off-diagonal entry. Since its rank is at most k-2, that edit must delete an immediate superdiagonal 1. To see this, U_k restricted to the first k-1 rows and last k-1 columns is an invertible upper-unitriangular all-ones staircase B. If an entry outside B changes, its rank k-1 persists. Inside B, an entry modification of size delta in cell (i,j-1) has determinant

    det(B+delta e_i e_(j-1)^T)=1+delta (B^-1)_(j-1,i).

Here B^-1=I-S, with S the immediate superdiagonal shift. For an off-diagonal edit the determinant can vanish only if j=i+1 and delta=-1. That is exactly deletion of a consecutive upper-triangular 1. If any other clique had a vertex between u and w, choosing it would make this pair nonconsecutive in the transversal, a contradiction. Hence all cliques are intervals. The same argument identifies every edited entry. This proves the exhaustive classifier, independent of characteristic.

## Fractal block meaning

The formula is a balanced Ferrers staircase: as r moves, each optimum uses two neighboring side lengths. If n expands to kn and the number of blocks expands to k(r+1), the optimal edit budget is exactly kR(n,r), with binom(k(r+1),ks) possible orderings of the two block sizes.

For comparison, allowing diagonal edits radically changes the picture: changing entries (2,2),(4,4),... to 1 merges consecutive row pairs and gives rank floor(n/2) at cost floor(n/2). The odd rows versus even columns submatrix has that rank and is untouched by any diagonal edits. This does not find the unrestricted optimal rigidity, and does not claim a rigidity construction with Valiant's parameters. The diagonal seam is essential, as is the difference between independent entry edits and reversing an entire tournament arc.

## Finite audit

Exhaustively enumerated all 1,052,741 binary zero-diagonal matrices at n=1,...,5; rank and Hamming distance were computed by binary row elimination and exact popcount. At every rank r<n, the min count and number of minimizers agree, with the respective counts:

- n=2: (1,1).
- n=3: (1,2,1).
- n=4: (1,1,3,1).
- n=5: (1,2,3,4,1).

Every minimizing matrix for r<n only deletes upper-triangular entries and its deletion blocks are consecutive intervals.

## Connections

- [Forest caterpillar equality](https://github.com/eliottcassidy2000/math/commit/97e0f2e35a207335ac6ccef0fcea4a78176b86d8): equality conditions force a geometric order rather than merely scalar counts.
- [Ordered path union and balanced cuts](https://github.com/eliottcassidy2000/math/commit/42eec031538a8120d70c05afb08d29023ac97eae): identical balanced-block quadratic tariff in a different extremal problem.
- [Tournament Witt staircase](https://github.com/eliottcassidy2000/math/commit/a0f1454d8efd968c65f11701a2005852e8cfbd75): impose A+A^T=J+I and the admissible minimum rank changes; cannot confuse unrestricted cell changes with paired arc reversal.
- [Cauchy's relative affine-flag Ferrers grid](https://github.com/eliottcassidy2000/math/commit/3eed1ab72571156cd812c475f867291fb73b8614): a combinatorial contact staircase is more than a scalar dimension. Here the marked order of interval blocks is forced by the low-rank condition.

No general circuit lower bound, factoring algorithm or cryptographic implication is claimed.