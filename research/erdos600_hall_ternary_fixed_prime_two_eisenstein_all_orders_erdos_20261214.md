# Fixed-prime Eisenstein ternary Hall repair in every order

For every \(n\ge3\), a Hall proxy-repair instance with \(n\) parents, at most \(3n+1\) rows of shape \((1,1,1)\), bounded incidence per parent, and integer physical coefficients \(O(n^5)\) has optimal repair error of algebraic degree exactly \(n\). The construction uses **Eisenstein at the same prime 2 for every order**. It needs neither Hilbert specialization nor the choice of a prime with an \(n\)th root of unity. The [concurrent root-of-unity construction](https://github.com/eliottcassidy2000/each-problem/blob/e91e41526a7e4396229c60bb0ec7353dc7d71fa9/erdos-600/hall-ternary-rows-full-degree-all-orders.md) is sharper in row count: it is exactly 3-regular. This is the proxy-error problem, not exact Hall leakage or Erdős #600.

## 1. Meet the real certificate with a quantitatively robust circulant

Use the [median and positive left-price certificate](https://github.com/eliottcassidy2000/math/blob/6a7a8afa9119137b72c677d71427b3b4b40b7368/research/erdos600_hall_ternary_equal_shape_radius_full_degree_all_orders_20261214.md). A row with positions \((l,m,u)\) and ordered gauged inputs \(a x_l<b x_m<c x_u\) has median proxy \(b x_m\). Its contribution to the linear load matrix consists of diagonal entries \(-a\) at \(l\), \(+c\) at \(u\), and off-diagonal entries \(+b\) at \((l,m)\), \(-b\) at \((u,m)\). A positive right eigenvector in the displayed strict median chambers and a positive left eigenvector with strict triangle inequalities on all row triples certify the eigenvalue as the global optimum: price the three errors by the left-vector coordinates; the pair-price coefficients \((\ell_i+\ell_j-\ell_k)/2\) give a universal lower bound by triangle inequalities and the signed continuation from the strict chamber.

Start with cyclic rows \((1,3,5)\) at \((i,i+1,i+2)\), adding the same coefficients at \((i,i+1,i+3)\) for \(n\ge4\), in both cases indices mod \(n\). Scale all by \(M=4\cdot10^6 n^5\). The load matrix before scaling is \(B_0=4I+3(S-S^{-1})\) for \(n=3\), and \(8I+3(2S-S^{-1}-S^{-2})\) otherwise. It is normal. The constant-vector eigenvalue \(t_0\) is isolated by a gap at least \(1/n^2\): for an \(n\)th root \(z\ne1\), \(|2z-z^{-1}-z^{-2}|\ge2-|1+z|\ge2(1-\cos(\pi/n))\), and \(n=3\) is immediate separately. This uses only the isolation of the constant direction, not simplicity of every other eigenvalue.

All edits below have perturbation operator norm \(\le100(n+2)\): there are at most \(n+1\) added rows each contributing at most \(1+9+2\cdot 6\) in entrywise norm, and every designated diagonal edit is at most 3 in total. Around \(M t_0\), take a circle of radius \(M/(2n^2)\). The normal resolvent bound ensures this circle remains free of eigenvalues along the straight perturbation, so its interior keeps exactly one simple eigenvalue, which is real by conjugation. Its distance from \(M t_0\) is at most the perturbation norm. For a unit right eigenvector (and likewise for the transpose), project orthogonally away from the constant vector: on that complement the unperturbed resolvent at the new eigenvalue has norm at most \(2n^2/M\). Thus the nonconstant component has Euclidean norm at most \(2n^2\|\Delta\|/M\). Choosing the positive orientation and rescaling its mean to one puts all entries in \((0.9,1.1)\) for the given \(M\). This range preserves every median order, including auxiliary triples \((1,5,9)\), \((4,6,8)\) and the changed base high coefficients, and ensures all left-vector triangle inequalities.

## 2. Program one regular nilpotent block over \(\mathbb F_2\)

The scaled base is zero modulo four. Put \(q=n-3\) and name the last three parents \(A=q,B=q+1,C=q+2\); the prefix is \(0,\dots,q-1\). Program the following mod-two off-diagonal columns with one auxiliary \((1,5,9)\) row per column: the column index is the median parent, and the named two off-diagonal destinations are the low and high parents in either order.

* For a prefix column \(j<q-1\), its destinations are \(j+1,j+2\). For column \(q-1\), if present, its destinations are \(A,C\).
* For each of \(A,B,C\), its destinations are the other two of those three parents.

Set the diagonal parities to 1 at \(A,B\) and 0 elsewhere by increasing one base high coefficient per column by 0 or 1. Each base family provides a distinct high occurrence per column. The resulting mod-two load matrix \(N\) is block lower triangular. Its prefix block is strictly triangular with 1 on the first subdiagonal. Its tail block is
\[
 T=\begin{pmatrix}1&1&1\\1&1&1\\1&1&0\end{pmatrix}.
\]
Here \(T^3=0\) and both left and right kernels are spanned by \((1,1,0)\). For \(q>0\), the final prefix column feeds the tail vector \(e_A+e_C\), which is not in the range of \(T\). The full matrix is nilpotent, since the diagonal blocks are nilpotent; it has nullity one, since the prefix kernel is its last coordinate direction and cannot be lifted through that tail input. Its right kernel is the tail vector \(e_A+e_B\); its left kernel is the first prefix vector \(e_0\) (multiply the last prefix column by a possible left kernel vector to force the tail price to vanish). For \(q=0\) just use \(T\).

Thus the characteristic polynomial of the integer load matrix is \(X^n\bmod2\). To make its constant term have valuation one, compute its determinant modulo four. If it is already 2 there, stop. Otherwise it is 0, and:

* If \(q>0\), add the row \((4,6,8)\) with low parent \(0\), median \(A\), high \(C\). Modulo four this is an update by \(2(e_0-e_C)e_A^\top\). For a mod-two matrix of rank \(n-1\), its adjugate is the outer product of its right and left kernel generators over \(\mathbb F_2\). The relevant cofactor combination is 1 by the kernel identities, so this update changes the determinant by 2 mod four.
* If \(q=0\), increase the base high coefficient at \(A\) by 2. The corresponding diagonal cofactor is 1 mod two for the same reason.

The resulting monic characteristic polynomial is Eisenstein at 2, so the global radius from §1 has degree \(n\). The prefix destination rule gives constant incidence even in the auxiliary rows. Only the real base scale grows with \(n\); the modular rows use a fixed coefficient inventory. Exact binary nilpotence, index \(n\), and determinant \(2\bmod4\) were replayed for every order \(3\) through \(80\).

## Archive mechanism

The [marked-read atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/marked-register-cross-topic-index.md) separates compatible projections from unmarked scalar coincidences. The bounded real perturbation preserves median witnesses; the mod-two left and right kernel read identifies a single coefficient which controls the mod-four obstruction. Neither read implies the other.
