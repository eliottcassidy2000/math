# Logarithmic literal tournament witnesses modulo every odd integer

December 10, 2026.

**Theorem.** For every odd \(M>1\) and every \(r\bmod M\) there is a strong tournament with at most \(C\log M\) vertices and Hamilton-path count congruent to \(r\). More precisely, for every sufficiently large **even** word length \(n\ge C'\log M\), a prescribed residue occurs in a binary interleaved graft word with exactly \(n\) letters. The length restriction is on letters; the two letters cost five and six vertices. The logarithmic order is optimal within this binary family by the word-count bound. This extends [the congruence expansion argument away from 2 and 3](hadamard_interleaved_exact_length_logarithmic_mixing_20261210.md) without a separate CRT fix-up word.

## Use two transitive suffixes instead of the cyclic suffix

Keep the [literal two-singleton graft](hardy_interleaved_suffix_exponential_count_family_20261210.md), the source-rooted triple, and the final singleton strong completion \(D+U\). After each two-graft move, append a transitive suffix of length 3 or 4, retaining the root. Its \(H\) is 1 and its two-bin count is \(2^s\); the corresponding \((D,U)\) matrices are
\[
 X=\begin{pmatrix}1&2\\16&16\end{pmatrix},\qquad
 Y=\begin{pmatrix}1&2\\32&32\end{pmatrix}.
\]
Both are invertible over every odd quotient. Unlike the cyclic suffix, neither erases the ternary address.

Set \(D=(YX^{-1})^{-1}=\operatorname{diag}(1,1/2)\) and \(A=D^4X=\left[\begin{smallmatrix}1&2\\1&1\end{smallmatrix}\right]\). The same balanced identities as in [Hardy's shear computation](hardy_interleaved_modular_coverage_20261210.md), up to the irrelevant scalar on \(D\), give \(L(6)\) and \(U(12)\). A third integral shear conjugate is
\[
 T=X\,U(192)\,X^{-1}
 =\begin{pmatrix}193&-12\\3072&-191\end{pmatrix}.
\]
It is a fixed signed word of total exponent zero, as are \(L(6),U(12)\).

## The integral subgroup transports all higher ternary digits

Let \(H=\langle L(6),U(12),T\rangle\) inside \(\mathrm{SL}_2(\mathbb Z)\). Its reduction mod \(M\) is the full \(\mathrm{SL}_2\) if \(3\nmid M\) and the full kernel of reduction to \(\mathrm{SL}_2(\mathbb F_3)\) otherwise. For the part prime to 3 the two ordinary shears suffice by row reduction. At 3 the three first jets \((L(6)-I)/3,(U(12)-I)/3,(T-I)/3\) span \(\mathfrak{sl}_2(\mathbb F_3)\): the first two span the elementary off-diagonals, and the last has diagonal \((1,-1)\). Each generator is unipotent of the form \(I+N\), \(N^2=0\). Taking its \(3^{j-1}\)-th power isolates the same jet at depth \(j\). In every principal layer the determinant-one condition makes the next error trace zero, so these three jets correct it; induction yields the whole kernel. For \(M=3^a m\), powers by \(m\) isolate the ternary generators without changing their jet span, and powers by \(3^a\) isolate arbitrary ordinary shears at \(m\). This proves the simultaneous image statement.

The kernel acts transitively on the primitive pairs with any one prescribed nonzero mod-3 reduction. Indeed at each layer \(j\), \(\mathfrak{sl}_2(\mathbb F_3)\ni B\mapsto Bv\) surjects onto the two next vector digits for nonzero \(v\). To see surjectivity, change basis so \(v\) is the first basis vector, and prescribe the first column of a trace-zero matrix. Use CRT with the ordinary primitive-pair orbit at \(m\).

## Fixed positive mixing and the surviving parity

The subgroup \(H\) is Zariski dense because it contains the two usual opposite nontrivial shears. [Bourgain–Varjú, Theorem 1](https://arxiv.org/abs/1006.3365) provides a uniform congruence gap on its images, also when the image is a proper subgroup of the ambient special linear group. On the pair space this gives a uniform Poincaré inequality on the subspace of functions that average to zero on every \(H\)-orbit: pull back one orbit at a time to the group, and sum. If there is no ternary factor there is just one orbit. Otherwise the orbits are exactly the eight nonzero mod-3 fibers, and both letters permute those eight fibers. The zero-fiber-mean subspace is therefore invariant under the two positive letters.

The equal-positive-length difference argument in [the previous mixing lemma](hadamard_interleaved_exact_length_logarithmic_mixing_20261210.md) applies verbatim on this subspace: all three generators are fixed balanced words, conjugate them simultaneously so all needed differences compare positive words of equal length, and use the positive walk variance. Conjugation by \(X\) preserves the subspace, even when it permutes the mod-3 fibers. It follows that the nonconstant part *inside* the fibers decays exponentially at a uniform rate. No signed letter is used in the actual random walk or witnesses.

The finite projection at 3 is periodic, not lost. Mod 3 the two maps read \((d,u)\mapsto(d+2u,b(d+u))\), \(b=1,2\). They exchange the four pairs with \(du\ne0\) and the four nonzero axes pairs. The source \((1,4)\) starts in the former, and every pair in the former has positive probability from every other within four letters (the elementary eight-state table below gives this directly). Hence the even-length projection relaxes exponentially to uniform on its four pairs; each of the three residues of \(d+u\) is read on that class. Since the fiber sizes are equal, after \(n\ge C'\log M\) the error from the uniform measure on the even class is smaller than a single point mass, because the entire pair space has at most \(M^2\) points. Every point on the even rail is then reached. For a prescribed scalar mod \(M\), choose a pair in the even class reading its mod-3 digit, lift to a unimodular pair with that exact scalar modulo \(3^a\) by adjusting \(d\), and choose \((r-1,1)\) on the part prime to 3. CRT gives the target pair.

For ease of replay, starting at any of \((1,1),(1,2),(2,1),(2,2)\) mod 3, the numbers of distinct endpoints after 1, 2, 3, 4 letters respectively are
\[
 (2,4,4,4),\quad(1,2,3,4),\quad(1,2,3,4),\quad(2,4,4,4).
\]
The nonconstant two-step mod-3 component contracts on the even class because the four-step matrix is strictly positive and doubly stochastic. Together the two contractions separate the finite parity selection from the growing number of higher ternary digits. Each physical witness adds at most \(6n+4\) vertices, is strong after the final completion, and need not attain the exact integer represented by the prescribed residue. Dyadic precision is not included here.
