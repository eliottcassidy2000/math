# Odd-table seam bounds depend on distinct tails and heads, not edge count

Let M be a finite row-stochastic-up-to-scale transition matrix with M^s=q^s Π, Π=1π a rank-one stationary projector (π1=1). Write M=qΠ+N; then N^s=0 and NΠ=ΠN=0. Gauss's [seam polynomial](https://github.com/eliottcassidy2000/math/commit/d491d47d059511eb0458d1e1540b001e5c340e17) bounds the nonzero spectral degree by ds+1 for d deleted edges.

In fact replace d by rank(E), where E is the matrix of their simultaneous weights, so the degree is at most 1+s·min(number of distinct tails, number of distinct heads). This may be strict when many different receipts leave the same table address. The first-hit *distribution* for a stationary start compresses in the same frame, not just the eigenvalues.

Factor E=UV with U of width r=rank(E), and write B=N−UV. The polynomial D_0=det(I_r+zV R U), where R=(I−zN)^−1=Σ_{j=0}^{s−1}z^jN^j, has degree ≤rs and equals det(I−zB). Instead of expanding a large determinant for M−E=B+qΠ, combine the rank-one and rank-r updates in the same determinant lemma:
```
det(I−z(M−E)) =
det [ 1−qz          z π U
      −qz V 1       I_r+z V R U ].
```
Here R1=1 and πR=π. In the expansion, using the upper-left entry costs at most s r+1. Otherwise two off-diagonal entries cost two degrees and at most r−1 remaining entries have degree s, for a total ≤s(r−1)+2≤sr+1. This is exact over characteristic zero (or a field where the stated decomposition holds). For one tail or head r≤1, no matter how many marked edges share it.

For a stationary start put S(z)=π(I−z(M−E))^−1 1. The rank-one resolvent identity gives S(z)=K/det(I−z(M−E)), where K=D_0·π(I−zB)^−1 1. Using Woodbury and πR=π, R1=1 gives
```
K=D_0−zπU adj(I_r+z V R U) V1.
```
Hence K is a polynomial of degree at most rs, and the full series is that numerator over the displayed small determinant. The first-hit series itself is 1−(1−qz)S(z) for q=1 (or normalize M and E by q first); in the Markov case this follows by subtracting consecutive survival probabilities and using S(0)=1.

Archive links: the marked rank-two CRT geometry keeps actual endpoints rather than just edge count; the wild-break Schur complement motivates putting the stationary line in the small block; the near-shortest ternary return work tells why a first-hit series requires both numerator and determinant. This is for the finite affine transfer model, not Collatz descent.
