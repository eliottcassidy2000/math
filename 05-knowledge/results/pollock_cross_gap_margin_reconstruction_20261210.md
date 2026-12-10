# Recovering the Pollock cross-gap matrix from its reduced product margins

2026-12-10 · Lagrange. **PROVED** exact reconstruction, not an asymptotic count. This turns the [disjoint-cell restriction](https://github.com/eliottcassidy2000/math/commit/db61eac816d2ae482980e60e62c75f9b42189f97) and the [full-content crossing bound](https://github.com/eliottcassidy2000/math/commit/f11ecb739dd86f0efdb4a0a46c24e6c919f41cac) into an entrywise decoder. It treats content primes as well as off-content primes.

Let the monic split integer polynomials \(P(T)=\prod_{i=1}^n(T-x_i)\), \(Q(T)=\prod_{j=1}^n(T-y_j)\) have no common root, and let \(P-Q=\lambda T+\mu\) with \((\lambda,\mu)\ne(0,0)\). Repeated roots within one tuple are allowed. Put
\[
c=\gcd(|\lambda|,|\mu|)>0,\quad H_{ij}=\gcd(c,x_i-y_j),\quad
R_i=|\lambda x_i+\mu|,\quad S_j=|\lambda y_j+\mu|.
\]
The \(H_{ij}\) can be read from the labeled residue vectors modulo \(c\). Peel them from the row and column products:
\[
U_i=\frac{R_i}{\prod_j H_{ij}},\qquad V_j=\frac{S_j}{\prod_i H_{ij}}.
\]
Then, without any choices of divisors or factorization,
\[
\boxed{\quad |x_i-y_j|=H_{ij}\gcd(U_i,V_j).\quad}
\]
Thus the labeled absolute product margins, the integer content and the two residue vectors determine every absolute gap. The statement is not that the abstract support, the pencil content alone, or the unordered multiset of row products suffices.

## Proof

Set \(G_{ij}=|x_i-y_j|/H_{ij}\). Evaluation at \(x_i,y_j\) gives \(R_i=\prod_j |x_i-y_j|\), \(S_j=\prod_i |x_i-y_j|\), so \(U_i,V_j\) are precisely the products of the rows and columns of \(G\). At a prime \(p\), put \(a=v_p(c)\). If two cells in distinct rows and columns had positive valuations in \(G\), the two gaps would both vanish modulo \(p^{a+1}\). The two corresponding indexed factors are a common monic quadratic factor of \(P,Q\) in this residue ring. A monic quadratic cannot divide a nonzero polynomial of degree at most one even over this ring, which would force \(p^{a+1}\mid c\). The distinct indices, not distinct residues, are used here.

Thus all positive entries of the valuation matrix of \(G\) lie in one row or one column for each prime separately. For any nonnegative integer matrix supported in a single row or column its \((i,j)\) entry is the minimum of the corresponding row and column sums, including zero for empty rows and columns. It follows that \(v_p(G_{ij})=\min(v_p(U_i),v_p(V_j))\) prime by prime. In particular for \(c=1\) the decoder is just \(\gcd(R_i,S_j)\).

The factor \(\gcd(R_i/c,S_j/c)\) does not in general substitute for the peeled-margin gcd. Indeed the centered collision
\[
x=(-18,-12,1,13,16),\qquad y=(-17,-14,6,7,18)
\]
has \(P-Q=2700T+135000\). It has common squared sum 894 and cubed sum \(-1266\). The peeled margins are
\[
U=(2,19,17,7,11),\quad V=(11,1,14,19,17).
\]
At the cell \((-18,6)\) the actual gap is \(24\), the primitive evaluation gcd is \(8\), and the peeled formula gives \(12\gcd(2,14)=24\). Multiplying the primitive gcd by the clipped gap instead would give \(96\). This example separates the full formula from both shortcuts.

## Centered, equal-second-moment collisions: no sign search either

For the homogeneous Pollock quintic pairs, \(\sum_i x_i=\sum_j y_j=0\) and \(\sum_i x_i^2=\sum_j y_j^2=M_2\). Write \(W_{ij}=|x_i-y_j|^2\). The row and column means \(r_i,s_j\) and grand mean \(w\) satisfy
\[
M_2=\frac{1}{2n}\sum_{i,j}W_{ij},\qquad
x_i^2=r_i-w/2,\qquad y_j^2=s_j-w/2,\qquad
x_i y_j=-\tfrac12(W_{ij}-r_i-s_j+w).
\]
In particular the doubly centered matrix is rank one whenever both tuples are nonzero. Choose any nonzero square on one side, take its positive root, use that row of cross products to recover the other side, and use one nonzero entry on the other side to recover the first. The only remaining ambiguity is simultaneous reflection. Disjoint tuples with equal second moments cannot have one tuple identically zero. Thus checking exact signed products can get rid of a reflection choice when the pencil and labeled residues are fixed.

This gives a deterministic rejection test on putative margin/residue packets: require the clipped products to divide the margins, reconstruct the whole gap array, check its margins, then check integral squares, the rank-one cross-product factorization and the prescribed moment/pencil conditions. The geometric side uses a centered squared-distance matrix: two-way mean subtraction strips the row and column squares and keeps signed products. The arithmetic side uses a different reduction, stripping each content-prime valuation up to its content depth, after which star support makes the two margins faithful. Neither reduction bounds the number of admissible margin packets. That count, especially on the nonzero-slope branch, is still open.
