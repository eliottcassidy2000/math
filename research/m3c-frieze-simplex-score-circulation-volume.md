# M3c score geometry plus a canonical cyclic remainder on the simplex

The archive's [runner M3c score chart](https://github.com/eliottcassidy2000/math/blob/3f08bd3ac027749a02eb2e3b4d5ec0945be898f4/research/m3c-frieze-tournament-simplex-exact-score-recovery.md) is a weighted gradient on the complete directed comparison mesh: D_ij=z_i−z_j. It has a two-row determinant frieze with columns (z_i,1), so signs alone can never produce a directed cycle. To preserve the full general signed tournament matrix S without pretending it is a score chart, add the following **canonical cyclic remainder**.

For any real skew matrix S on n vertices write 1 for the all-ones vector and z=S1/n. Then z is centered and
```
S = D + C,    D = z 1^T − 1 z^T,    C1=0.
```
This is the unique gradient plus circulation decomposition and is orthogonal using the sum over unordered edge squares: inner product <(x_i−x_j), C_ij>=sum_i x_i(C1)_i. Thus D is the least-squares runner-type score chart for S. Preserve, in addition, the triangular curls c_ijk=S_ij+S_jk+S_ki. For a named anchor o the binom(n−1,2) curls c_oij are freely specifiable independent coordinates of the circulation: set b_ij=c_oij and b_oi=0, extend skew-symmetrically, and subtract the gradient of b1/n. This preserves all those curls and forces row sums zero. Uniqueness follows because a field with all anchored curls zero is a gradient. Therefore after retaining the n−1 score parameters the correct extra dimension is binom(n−1,2), exactly the old fixed-Hamiltonian-path tiling coordinate count (the bases are different, not a claimed bit bijection). Triangles are tests for a single known margin at every edge; they need not suffice for the separate mixed-precision frieze constraints.

**Simplex volume reads both channels.** Use the old origin-marked simplex with vertex rows of I+S. Its determinant admits the exact factorization
```
det(I+S)=det(I+C) [1+n z^T (I−C²)^(-1) z].
```
In an orthonormal basis with 1/sqrt(n) first, the diagonal blocks of I+S are 1 and I+C on its perpendicular complement; the off-diagonal blocks are −sqrt(n) z^T and sqrt(n) z. Take their Schur complement. The symmetric part of (I+C)^(-1) is (I−C²)^(-1), which yields the formula. Divide by n! for Euclidean volume. At C=0 this is the archived volume factor 1+n||z||². For a regular tournament, the M3c least-squares chart is zero, but every volume contribution beyond 1 comes entirely from C. For the three-cycle the determinant is 4 although its score chart alone has determinant 1.

An energy check derives the same separation: sum over unordered triples of c_ijk² is n times sum over unordered edges of C_ij². Expanding the cross terms gives a correction −sum_i (C1)_i² to n times the edge sum, which vanishes here. This gives an exact weighted second moment of the cyclic content, but only the named curls recover it. None of this selects Mondrian geometry or establishes a complexity-class collapse.
