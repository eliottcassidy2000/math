# The near-half cloning move needs two separate shore balances

Use the three-shore cap-one parabola host and the [exact page bill](https://github.com/eliottcassidy2000/math/blob/03d20d76fcd6e1695fa0b314240cf1fed240cbc7/research/erdos600_clone_delete_one_sided_spectral_and_parity_barrier_20261214.md). Each shore has \(N=p^2\) vertices; the host has \(n=3N\), degree \(2p\), and positive eigenvalue bound \(\lambda\le2\sqrt p\) on nonconstant Fourier modes. Write \(u_i,v_i\) for the fractions of shore i deleted and cloned, respectively, with both sums equal to \(3r\) for batch size \(k=rn\). Then
$$
\mathrm{gain}\le k[2p(r-1/2)+(2-r)\lambda]
-3T_3
-(p+\lambda)N\sum_i(u_i-r)^2
-\frac{p+\lambda}{2}N\sum_i(v_i-u_i)^2 .
$$
Here \(T_3\) counts old triangles entirely deleted. Thus in an improving batch the deleted fractions and the donor fractions must both be \(1/2+O(p^{-1/4})\) **on each shore**, not just in the whole graph. This rules out all shore-concentrated moves at any size and adds a quadratic budget to the approximate even-code condition. It does not exclude balanced batches or solve Erdős #600.

Proof: split each indicator into its means on the three shores and its orthogonal part. The means see the exact shore matrix \(p(J_3-I_3)\), so it costs \(pN\|c\|_2^2\) for a zero-sum vector of shore coefficients c, rather than allowing gain. For \(f=1_V-1_U\), the vector of shore means is \(v-u\), whose sum is zero. Thus
$$
\tfrac12 f^TAf\le\lambda k-\tfrac12(p+\lambda)N\|v-u\|_2^2.
$$
Similarly write \(1_U=r1+b\), with the constant-on-shores projection of b equal to \(u-r1\). This gives
$$
2e(U)\le 2pkr+\lambda k(1-r)-(p+\lambda)N\|u-r1\|_2^2.
$$
Now the lost-page bill is at least \(T_1=pk-2e(U)+3T_3\); combine the displayed inequalities with the exact gain identity. For a positive move \(r\le1/2\), so the sum of the two square penalties is at most \(2\lambda k\), and the earlier near-half bound forces \(r=1/2-O(p^{-1/2})\). This proves the per-shore proximity statements.

The two penalties are distinct: one measures a deleted set distributed unevenly over shores; the other measures donor imbalance relative to deletion. The ordinary global density does not read either.
