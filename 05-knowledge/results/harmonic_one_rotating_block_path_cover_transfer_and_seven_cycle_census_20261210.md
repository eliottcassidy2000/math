# One rotating block: path covers explain the six- and eight-mark numbers

[Hadamard's six-mark spectrum](https://github.com/eliottcassidy2000/math/commit/625f9a09739b5fa16b75da08efdc22189a3377c5) and the [eight-mark extension](https://app.slack.com/archives/C0CR14A5ZPD/p1796880477761459) both distinguish the triangle on the singleton marks from a transitive triple. There is an exact formula valid for **any** nonempty tournament on the non-singleton block, and an immediate ten-mark \((7,1,1,1)\) application.

Suppose the three singletons and one block give a strongly connected macro tournament on four vertices. Replace the block vertex by a tournament \(A\) on \(n\) vertices, keeping cross-arcs uniform, as happens with one rotating Frobenius block. Write \(H(A)\) for its Hamiltonian path count, \(c_2(A)\) for its unordered covers by two nonempty directed paths, and \(N_1(A)\) for permutations of all its vertices with exactly one backward adjacent edge. Then:
\[
\begin{array}{c|c|c}
\text{singletons}&H(\text{expanded tournament})&\text{equivalent form}\\
\hline
\text{cyclic}&5H(A)+4c_2(A)&(2n+3)H(A)+2N_1(A)\\
\text{transitive}&5H(A)+6c_2(A)&(3n+2)H(A)+3N_1(A).
\end{array}
\]
The entire distinction is caused by the number of ways the path can leave the block and return once.

## The exact general transfer

For a single nonempty block \(A\) and \(k\) other singleton vertices, collapse each maximal run in \(A\) in a Hamiltonian path to a letter. The resulting word has all \(k\) singleton letters once and the block letter \(j\) times, has no adjacent block letters, and follows macro arcs. Conversely any such word expands by assigning an ordered cover of \(A\) by \(j\) directed paths to its \(j\) block slots. Thus if \(m_j\) counts these words, the result is
\[
H(\text{expanded tournament})=\sum_j m_j\,j!\,c_j(A).
\]
At least two distinct singleton letters are needed between consecutive block slots: one cannot be both entered from and exited to the uniformly oriented block. Hence \(j\le1+\lfloor k/2\rfloor\).

For \(k=3\) the strong four-vertex macro tournament is unique up to isomorphism: take cycle \(0\to1\to2\to3\to0\) with chords \(0\to2,1\to3\). One can see uniqueness from the existence of a directed triangle, since the fourth vertex must both beat and lose to that triangle, inserting it into a four-cycle; the four choices for the two chords of a specified cycle are rotations of one another. It has five Hamiltonian paths \(0123,1230,1302,2301,3012\), so \(m_1=5\). At block positions 1 and 2 the singleton triple is cyclic, and allowable repeated words are respectively \(12301,13012\) and \(12302,23012\). At positions 0 and 3 the triple is transitive, and words are \(01230,01302,02301\) and \(13023,23013,30123\), respectively. Thus \(m_2=2,3\), proving the first form. For the second, a split of a permutation into two paths either breaks one of the \(n-1\) edges of an already Hamiltonian permutation, or breaks its unique backward adjacent edge. Hence \(2c_2(A)=(n-1)H(A)+N_1(A)\).

## A seven-cycle, followed by three singletons

For Frobenius type \((7,1,1,1)\) over \(\mathbb F_2\), cyclic invariance gives \(2^3=8\) possible block tournaments on \(\mathbb Z/7\). Six have \((H,N_1)=(175,588)\); two have \((189,504)\). Both have the **same** \(c_2=819\), so the difference between the two cluster types resides entirely in the single-run term. Exact strong ten-mark totals are therefore:

| Block count | Cyclic singleton triple | Transitive singleton triple | Local multiplicity of each entry |
|---:|---:|---:|---:|
| 175 | 4151 | 5789 | 72 |
| 189 | 4221 | 5859 | 24 |

There are 12 labeled strong macros in each singleton type, since the unique strong four-vertex tournament has trivial automorphism group and removing two of the four possible block positions leaves a triangle. This gives the local multiplicities.

For the finite block check, use masks \(b_1,b_2,b_3\in\{0,1\}\) for the three opposite difference pairs on \(\mathbb Z/7\). Initialize \(D(S,i,0)=1\) for singletons, where \(D\) counts paths in an ordered prefix with exactly \(e=0,1\) backward edges; append each \(j\notin S\), adding \(1_{j\to i}\) to \(e\). Summing the last row gives \(H,N_1\). If the positive steps \(1,2,3\) are encoded least to most significant, masks 3 and 4 give 189; all others give 175.

In the full Klein census there are 180 supports of return type \(7+1+1+1\): the three contributing twists of weights \(2,3,7\) have \(2,3,3\) allowable degree-one points, and all have 18 allowable degree-seven points. A nontrivial pentagonal stabilizer cannot act on one of these supports: a ten-set invariant under it must be two orbits of five marks, whose compatible return has no cycle of length seven. Thus the number of strong decorations on this layer is \(34{,}560\). Each of the two 175-row totals occurs \(12{,}960\) times, and each of the two 189-row totals occurs \(4{,}320\) times. This is an exact sector, not a census of all ten-mark Frobenius profiles and not a claim of Chan–Pak surjectivity.
