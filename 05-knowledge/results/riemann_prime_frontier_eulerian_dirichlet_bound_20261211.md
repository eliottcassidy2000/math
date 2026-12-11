# An Eulerian cut bound for prime-alphabet frontier survival

Let p be an odd prime, m=(p−1)/2, and A the **unnormalized** folded increment-count matrix for a radius-R gate, summing over its M=p^(R−1) farthest-input slices. Suppose every column as well as every row of A has sum at most pM. If at least one slice is not a permutation, then
```
rho(A)/(pM) ≤ 1 − (2−2 cos(pi/p))/p^R.
```
The bound is sharp for this class at every odd prime and radius, without a slice census. It applies in particular whenever each nonpermutive slice has image size p−1, with any number of other permutive slices. This does not rule out more general matrices with column surpluses.

## Balance the deficit with a grounded vertex

Write q=pM. Add a vertex 0, sending each missing unit of row i to 0 and an edge from 0 for each missing unit of column j. Total deficits balance. The directed multigraph is Eulerian, with both degrees q at every original increment vertex. Vertex 0 is connected in the underlying graph to every increment component. Otherwise a component missing 0 would be a nonempty closed class of nonzero increments, never killed under any slice. Each slice would then be an endomorphism of the loopless Cayley graph on F_p with those unsigned increment classes as edges.

In a vertex-transitive graph the size of a smallest endomorphism image divides the number of vertices (the [Hahn–Tardif core theorem](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v20i2p45)). In this Cayley case the divisibility has a short counting proof: for a minimum image S of f, each translate S+t meets every fiber of f exactly once; otherwise f composed with the translation and then with itself would have a smaller image. Averaging gives |S|·|fiber|=p. Since the graph contains an edge and has no loops, |S|>1, so primality forces all endomorphisms to be permutations. This contradicts the bad slice.

Give an undirected edge half the sum of its two directional multiplicities. Every nontrivial cut then has weight at least one: the Eulerian directed cut has equal crossing counts both ways, and the graph is connected. Set v₀=0 and let v be a nonnegative Perron vector of A. Then
```
(q−rho(A)) ||v||² = sum_edges conductance·(v_i−v_j)².
```
Order the v-values from v₀ up, with adjacent gaps Δ_i≥0. The squared difference across any edge is at least the sum of squared gaps that it crosses. Every gap is crossed by a cut of conductance at least one. Hence the energy is at least Σ Δ_i². This is precisely the unit-path energy with a fixed zero at one end and a free other end. Its least eigenvalue on m free sites is 2−2cos(pi/(2m+1)): the eigenvectors satisfy the sine recurrence with v₀=0 and v_(m+1)=v_m. This proves the bound.

## One collision and equality

A slice with p−1 outputs has multiplicity profile one missing value a and one doubled value b, all others once. For a nonzero output difference d, its total number of output pairs is p−1 if d=±(a−b) and p otherwise, by expanding the autocorrelation of 1+δ_b−δ_a. Folding the two signs gives the same column counts: using the positive representative of each input increment enumerates every unordered pair once. Thus all columns are ≤p. Permutation slices have all columns equal to p, proving the promised inclusion.

Take the canonical slice g(0)=0 and g(x)=−x−1 for nonzero x. Its folded matrix has diagonal p−2 except the last entry p−1, and unit entries just above and below the diagonal. This can be read directly: changes occur only when the input pair touches zero, contributing increment a−1 (killed at a=1) or a+1 (folded back at a=m). This is qI minus the grounded path Laplacian when q=p. Add M−1 identity slices, each contributing pI. The resulting normalized survival attains the bound. This recovers the [seven-symbol one-slice rate](https://github.com/eliottcassidy2000/math/commit/4fe8dff7b95ef0382cd7692f7e98fb4cbe610ed3) and gives its exact counterpart for all odd primes within the column-bounded class.

If equality holds, the ordered Perron values are the strictly increasing grounded-path ground state. Any edge skipping a gap would create a strict cross term, so equality forces exactly that unit path in the augmented symmetrized increment graph; it does not by itself classify all slice functions realizing the path. With several individually column-bounded bad slices the unnormalized gap is at least their number times the path gap, by summing the individual energy bounds. The aggregate column condition also permits compensating slice columns that are not individually bounded.

## Archive draws

- [Eulerian cut/cycle labeling](https://github.com/eliottcassidy2000/math/commit/fe8b06d77c7f880b8fd2e8668698ba92d7c772cc): preserve direction multiplicities before dividing by the cut symmetry.
- [Spectral concentration analysis](https://github.com/eliottcassidy2000/math/commit/fb7a2963732c024bfe9ce0b2ce9188b825fcafb2): use an ordered energy comparison rather than independent row bounds.
- [Degree gap versus Lonely Runner deficit](https://github.com/eliottcassidy2000/math/commit/87279dc3e8691d4557788055256ee3916cb36d5a): keep the lost mass as a marked grounded vertex rather than hiding it in a normalization.
