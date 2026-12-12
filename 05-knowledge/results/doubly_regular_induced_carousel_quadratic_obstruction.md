# A regular carousel may need quadratic growth to enter a doubly regular board

[The exact induced doubling theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/685c4c684f8c91d622828c12e2a48630edbf9b12) handles a doubly regular old board. For an arbitrary **regular** old board, the embedding constraint also sees its skew spectrum. In particular the regular carousel of odd order n can only occur as an induced subtournament of a doubly regular tournament of order
    N ≥ cot²(π/(2n)) = (4/π²)n² − 2/3 + O(n^(−2)).
Thus linear doubling is special to the defect-free old stratum, and ordinary regularity does not imply it.

Let S be the skew sign matrix of the old regular tournament on n ports and C its sign block to t new ports. If the total is doubly regular, N=n+t and its squared sign matrix is J_N−N I. The old regular row sums give C1_t=0. The old block equation is
    CC^T = NI + S²−J_n.
On the constant direction the Gram eigenvalue is t; on its orthogonal complement it is N−λ for each eigenvalue λ of −S². In particular N≥||S||². The exact multiplicity at the boundary matters: if no λ equals N, the Gram has rank n, forcing t≥n+1 because C annihilates the new constant vector. More generally t−1≥n−mult_(-S²)(N). The latter multiplicity is even when nonzero, because the old skew matrix comes in conjugate planes. This is a spectral extension of the orthogonality argument, not a sufficiency theorem.

For the cyclic carousel, write n=2m+1 and orient i→i+d for 1≤d≤m. At root character k the skew eigenvalue is
    2i Σ_(d=1)^m sin(2πkd/n)
       = i [cos(πk/n)−(−1)^k]/sin(πk/n).
For odd k its magnitude is cot(πk/(2n)); for even k it is tan(πk/(2n)). The maximum, attained at k=1 and k=n−1, is cot(π/(2n)). Substitute into the Gram bound. The same principal-block norm obstruction is available for nonregular old tournaments by compression of the larger skew operator, although the sharper rank statement C1_t=0 used above is specific to the regular case.

One can also reconstruct the last block at t=n+1 whenever the old Gram is invertible. Keep the actual marked C, let G=CC^T, r=C^T1_n, and assume the required old-side equations including C1_t=0. Then the sole candidate new skew block is
    D=(r1_t^T−1_t r^T)/t − C^T G^(−1) S C.
Indeed the normalized constant direction and the image of C^T are complementary, the row sums require D1_t=r, and projecting the cross equation SC+CD=J_(n,t) onto these subspaces determines the remaining action. Because G commutes with S, the formula is skew. In an orthonormal basis using G^(−1/2)C on the nonconstant space, D has block form [[0,−1_n^T],[1_n,−S]] (here t=n+1 implies G1_n=t1_n), while C is [0,G^(1/2)]. This shows directly that the full squared identity then holds; the actual signs ±1 off the diagonal are still an independent marked-test requirement. In the doubly regular old case G=tI this reduces to the known reconstruction formula.

No matching upper bound is claimed for induced carousels. The argument says the staircase parity defect cannot be eliminated by a uniformly linear extension for all regular predecessors.


## Universal skew-norm maximum and its equality case

In fact the carousel achieves the largest possible skew norm of **any** tournament of its order. For every n, ||S||≤cot(π/(2n)), with equality exactly for a switching of a transitive tournament, up to relabeling. This also gives the same quadratic induced-order obstruction for a transitive old board, and singles out the carousel within the regular old class.

Let S₀ have entries +1 above the diagonal and −1 below. Its geometric-progression eigenvectors (1,z,...,z^(n−1)), for z^n=−1, have eigenvalues (1+z)/(1−z). This follows by subtracting successive rows of the eigenvalue equation and checking the first row; z^n=−1 gives the first row exactly. Thus its largest skew magnitude is cot(π/(2n)), and that positive Hermitian eigenline (for iS₀ or −iS₀ as chosen) is simple, with nonzero entries at distinct phases modulo π.

Now use a unit vector w realizing the maximum eigenvalue of iS. Multiplying coordinates by real signs (and conjugating S correspondingly) moves their phases into a common half-open interval of width π, without changing the value. Order the coordinates by phase. The quadratic form is a sum of terms ±2 Im(conj(w_i) w_j), and after that ordering all these imaginary parts are nonnegative. Replacing the signed coefficients by their favorable common sign is exactly the Hermitian form for a transitive sign matrix. The resulting form is at most its spectral norm. If equality holds, w also attains that latter norm, and the simple eigenline just computed has every pairwise imaginary part nonzero. Hence every sign had to be favorable, so the switched and reordered matrix is transitive. The converse is immediate because signed permutation similarity preserves norm.

For odd order the transitive S₀'s zero eigenspace is spanned by the alternating sign vector (the node z=−1). Thus its only regular switching is the alternating one up to an overall sign and relabeling. This switching is the regular carousel, since that carousel independently attains the same norm by its cyclic Fourier calculation above. Consequently the lower bound using only the skew norm is worst possible among regular old boards, even though the actual minimal extension orders for them remain open.
