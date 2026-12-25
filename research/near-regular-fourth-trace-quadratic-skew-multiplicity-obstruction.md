# A quadratic fourth-trace gap from even skew multiplicities

The linear shore relaxations in [Ramanujan](https://github.com/eliottcassidy2000/math/commit/8637a793b840464339939ff864613c9642a5ceb7), [Lagrange](https://app.slack.com/archives/C0CR5PHT4LR/p1798242467212899), and [Parmenides](https://github.com/eliottcassidy2000/each-problem/commit/8e25b0cd19b95102eb65ca2665955ad4ee5d2deb) cannot be attained asymptotically. The defect ledger must be **quadratic**, not linear. This uses the actual square of a real skew matrix, rather than relaxing it to a signed degree graph.

**Theorem.** If S is a near-regular tournament signed skew adjacency of order n divisible by four, then
  tr(S⁴) ≥ n³+n+n²/2−4n.
Together with the earlier trace congruence one can round the excess up to a multiple of 64. No matching construction claimed.

## Proof
Let n=4k and s=S1, so s has n/2 entries +1 and n/2 entries −1. In particular s is orthogonal to 1 and ||s||²=n. As in the [even near-regular trace ledger](https://github.com/eliottcassidy2000/each-problem/commit/cd46172dc23a65fb16311969e73eef8086190344), write (S²)_ij=4C_ij within either shore, and 2−4D_ij across. Define symmetric zero-diagonal W by w_ij=−C_ij within shores, D_ij across. Let U=Σsame C²+Σcross D(D−1), c=Σsame C where all sums are over unordered pairs. Then 
  F=tr S⁴=n³+n+32U,
  Σ_(i<j)w_ij²=U+k+c,
  |c|≤U.
These are just the residue ledger and row-sum identity, not an extra spectral assumption.

The actual matrix identity, including the diagonal, is
  −S² = B+4W,     B=(n−1)I−J+ss^T.
The spectrum of B is explicit: 2n−1 on s, −1 on 1, n−1 on their common orthogonal complement. On the other hand −S² is the positive semidefinite square of a real skew matrix. Every eigenvalue occurs with **even multiplicity**, including zero because n is even: the real skew normal form consists of two-dimensional blocks [0,a;−a,0], and their squared negative equals a²I₂.

Write the eigenvalues of both real symmetric matrices in descending order. The top pair of B is (2n−1,n−1), the bottom pair is (n−1,−1). Each corresponding pair of eigenvalues of −S² is equal. For any real z and any a,b, (z−a)²+(z−b)²≥(a−b)²/2. Thus these disjoint top and bottom pairs alone cost n²/2+n²/2=n² in the sorted squared spectral distance. Hoffman–Wielandt now gives
  n² ≤ ||(−S²)−B||_F² =16||W||_F²=32(U+k+c)≤32(2U+k).
Hence 32U≥ n²/2−16k = n²/2−4n. This proves the result.

For completeness the symmetric spectral inequality here is elementary: write tr(AB) in the two orthonormal eigenbases as Σ λ_i(A)λ_j(B)|<e_i,f_j>|². The squared-overlap matrix is doubly stochastic; the rearrangement bound gives tr(AB)≤Σ_i λ_i(A)λ_i(B) with both spectra sorted. Expand ||A−B||_F² to obtain the inequality.

## Structural consequence
The formal signed graph can place a few degrees around the two score poles with only O(n) residue energy. But its putative −S² has two isolated simple eigenvalues at opposite ends of a large spectral gap. Both must acquire partners in any real skew-adjacency square, which costs order n² in the embedded Frobenius metric. This is the exact point at which the scalar ledger ceases to be a faithful physical model. In particular no asymptotic linear-gap extremizer exists, independently of the details of the positive or negative shelf.

Compare the archive [signature simplex](https://github.com/eliottcassidy2000/math/blob/18cdc2583777d4153e4bc4c30273d6707f131b3e/01-canon/theorems/THM-4911-the-signature-simplex-of-a-tournament-equicentric-equilateral-skew-hadamard-and-the-fano-line-code.md), which treats the underlying skew-square simplex spectrum, and [two root-system registers](https://github.com/eliottcassidy2000/math/commit/045b0b21798078fce55bd453b35ec412721545aa). The [embedded DRT root lattice](https://github.com/eliottcassidy2000/math/commit/190f82fd82867a9781790a158912127f5a7eb3f1) also distinguishes an arbitrary numerical model from a physical skew square. This theorem does not prove nonexistence of any DRT or Hamilton extremal result.
