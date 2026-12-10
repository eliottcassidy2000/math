# Path reversal recovers positivity on the intrinsic cyclotomic lattice

December 10, 2026. The [scaled-board obstruction](scaled_cyclotomic_positive_balanced_trace_determinant_gap_20261210.md) shows that the scaled lattice cannot keep both positivity and integral self-duality if transport is self-adjoint. There is a concrete repair that keeps the transport **and** the intrinsic gluings: enlarge only to the unscaled polynomial lattice and carry the exact scale quotient as separate comparison data. On it a path graph gives the positive integral pairing, and path reversal is the exact unit that changes the indefinite weighted trace into that pairing.

## A complete divisor board is an integral path

For \(m\ge3\), put \(n=m-1\) and let \(T\) be the symmetric adjacency matrix of the path on \(n\) vertices. Write \(P_k(t)=U_k(t/2)\), equivalently \(P_0=1,\ P_1=t,\ P_{k+1}=tP_k-P_{k-1}\). The characteristic polynomial of \(T\) is
\[
P_n(t)=\prod_{\substack{d\mid2m\\d\ge3}}\Psi_d(t),
\]
where \(\Psi_d\) is the primitive real cyclotomic polynomial. The path recurrence yields \(P_n(2\cos\theta)=\sin(m\theta)/\sin\theta\); its roots \(2\cos(k\pi/m)\) for \(1\le k<m\) enumerate all inverse pairs of \(2m\)-th roots other than \(1\) and \(-1\). The identity follows.

The map \(a(t)\mapsto a(T)e_1\) identifies \(\mathbb Z[t]/(P_n)\) with \(\mathbb Z^n\), because \(P_j(T)e_1=e_{j+1}\) for \(0\le j<n\). Under this identification the ordinary dot product is integral, positive definite and unimodular, and multiplication by \(t\) is self-adjoint. Multiplication by any integer scale \(s t\) remains self-adjoint on the same enlarged lattice.

Let \(J\) reverse the path. It is exactly multiplication by the unit \(u=P_{n-1}(t)\) on the polynomial order: both \(J\) and \(P_{n-1}(T)\) commute with \(T\) and send the cyclic vector \(e_1\) to \(e_n\). In particular \(u^2=1\). If \(\lambda\) reads the coefficient of \(t^{n-1}\) in reduced coordinates, then the pairing \(\lambda(ab)\) is the dot product with \(J\) on one argument. Indeed \(\lambda(a)=e_n^{\mathsf T} a(T)e_1\), since the walk from the first to the last vertex needs at least \(n-1\) steps and has one path of that length. Twisting by \(u\) cancels \(J\), yielding the dot product:
\[
\lambda(uab)=\langle a(T)e_1,b(T)e_1\rangle .
\]
Equivalently at the root \(2\cos(k\pi/m)\), \(u\) has sign \((-1)^{k+1}\), and the positive weight \(u/P_n'\) is \(2\sin^2(k\pi/m)/m\). This exhibits the sign repair and the integral lattice at the same time.

## The exact repair on the 3,5,7 board

If \(m=\ell\) is odd prime, the divisor board above is precisely the opposite-signed Pell pair \(\Psi_\ell,\Psi_{2\ell}\). For distinct such primes these whole paired packets have unit cross-resultants (their orders are neither equal nor related by any prime-power ratio). Thus integral CRT identifies the unscaled board of both signs at \(3,5,7\) with the direct sum of the **path orders of ranks \(2,4,6\)**. The sum of the three path dot products is positive, unimodular and balanced, retaining the same scaled coordinate \(x=2t\) as a self-adjoint operator. At the same time the intrinsic sign overlaps are not normalized away: they are still present inside each path order, with [total dyadic comparison rank six](pell_prime_sandwich_cyclotomic_norms_and_dyadic_overlap_20261210.md).

For every scale \(s\ge1\) and every monogenic board of total degree \(D\), the inclusion of the scaled polynomial lattice \(\mathbb Z[s t]\) in the unscaled polynomial lattice \(\mathbb Z[t]\) is diagonal in their respective power bases: the \(j\)-th diagonal entry is \(s^j\), \(0\le j<D\). Hence the change of lattice carries exactly
\[
\mathbb Z[t]/\mathbb Z[s t]\quad\text{as an additive quotient}\quad
\simeq\bigoplus_{j=0}^{D-1}\mathbb Z/s^j\mathbb Z .
\]
For scale two and degree twelve this is 66 bits of scale defect, separate from the six intrinsic sign bits in normalization/unscaled order. This is an exact sequence of additive quotients, not an assertion that the 66 and six split independently inside the full normalization quotient.

Thus a finite model can keep the balanced positive trace on the intrinsic order and retain every additional scale carry as explicit comparison data. It does not make the scaled order itself positively self-dual, nor produce an absolute arithmetic geometry.
