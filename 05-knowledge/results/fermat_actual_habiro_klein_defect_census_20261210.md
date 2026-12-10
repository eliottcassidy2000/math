# How often a three-generator Habiro obstruction board fails

Fix an odd prime \(p\). For a three-dimensional elementary abelian mark \(E\), [the Plücker description of tame conductor tests](fermat_actual_habiro_plucker_conductor_row_spaces_20261210.md) identifies the six-dimensional test space with the split Klein quadric space \(V=\bigwedge^2(E\oplus\mathbf F_p e_0)\). Write \(Q(z)\operatorname{vol}=z\wedge z/2\). For a target \(d\)-space \(L\subset V\), let \(L_{\mathrm{tame}}=\langle z\in L:Q(z)=0\rangle\). This is the largest realizable subspace of \(L\), not merely a bound on it: each null vector is a legal conductor direction, and all legal directions are null. Set \(D(L)=d-\dim L_{\mathrm{tame}}\).

Put \(N=(p^2+1)(p^2+p+1)\). Among all \(d\)-subspaces the exact counts are:

| \(d\) | \(D=1\) | \(D=2\) |
|---:|---:|---:|
| 1 | \(p^5-p^2\) | 0 |
| 2 | \(N(p^3-p)\) | \(p^4(p^3-1)(p-1)/2\) |
| 3 | \(N(p^2-1)\) | \(Np^2(p-1)^2/2\) |
| 0 or \(d\ge4\) | 0 | 0 |

No other positive defects occur. Subtract these columns from the Gaussian total \({6\brack d}_p\) to get the number of realizable boards. In particular **a uniformly chosen 2-space fails with probability \(1/2+O(p^{-1})\), but a 3-space fails with probability \(1/(2p)+O(p^{-2})\)**. These probabilities are over target subspaces, not over primes or randomly chosen marks. For \(p=3\) the three-space distribution is \(30{,}500\) realizable, \(1{,}040\) of defect one, and \(2{,}340\) of defect two. Direct enumeration of reduced row echelon matrices using \(Q(x,y)=x\cdot y\) agrees.

## Proof of the census

Let \(J=\operatorname{rad}(Q|_L)\), using the polar form to take the radical. Since \(p\) is odd, \(J\) is totally singular. In \(L/J\), the null vectors span unless the nondegenerate quotient is nonzero anisotropic. Indeed any isotropic nondegenerate space splits off a hyperbolic pair \(e,f\) with polar pairing 1, and for any vector \(u\) orthogonal to this pair, \(u+e-Q(u)f\) is null. Over \(\mathbf F_p\) a nondegenerate anisotropic space has dimension at most two. In that case the null vectors of \(L\) are exactly \(J\), giving \(D(L)=\dim L/J\).

Fix an \(s\)-dimensional totally singular \(J\). The quotient \(J^\perp/J\) is split of dimension \(2m=6-2s\); this follows by completing \(J\) to \(s\) hyperbolic pairs. For \(a=1,2\), each anisotropic \(a\)-subspace of this quotient yields exactly one \(L\) of dimension \(s+a\) with radical exactly \(J\): take its full preimage in \(J^\perp\). Conversely every defect-\(a\) subspace comes this way. A split \(2m\)-space has \(p^{2m-1}-p^{m-1}\) nonsingular lines: for \(Q(x,y)=x\cdot y\), there are \(p^m+(p^m-1)p^{m-1}\) null vectors including zero, and divide the remaining vector count by \(p-1\).

For \(m\ge2\), the number of anisotropic planes is
\[
 \frac{|O^+(2m,p)|}{|O^-(2,p)|\,|O^-(2m-2,p)|}
 =\frac{p^{2m-2}(p^m-1)(p^{m-1}-1)}{2}.
\]
All anisotropic planes have the same finite-field isometry type; Witt extension makes them a single orbit; their orthogonal complements have minus type, and the setwise stabilizer is the displayed product (compare [Cameron's orthogonal-group order formulas](https://webspace.maths.qmul.ac.uk/p.j.cameron/class_gps/ch6.pdf)). For \(m=0,1\) there is no anisotropic plane; for \(m=0\) there is no nonsingular line either.

The ambient split six-space has \(N\) singular lines, by the same null-vector count. It has \(N(p+1)\) totally singular two-spaces: each singular line is in \((p+1)^2\) such planes, counted by the singular lines in its split four-dimensional quotient, and each plane contains \(p+1\) lines. The only other radical size to consider is three, whose split quotient is zero. Substitution gives the table. Comparing degrees and leading coefficients against \({6\brack d}_p=p^{d(6-d)}(1+O(p^{-1}))\) gives the two asymptotics.

## Which failures are genuinely geometric?

Defect one is permanent under field extension: the rank-one quotient stays rank one, so extending scalars supplies no missing Plücker directions. A defect-two quotient is an anisotropic binary form and becomes hyperbolic over precisely the even-degree extensions of \(\mathbf F_p\). Over an odd-degree extension it still contributes defect two; over any even-degree extension it contributes zero. Thus for a random three-space, the leading \(1/(2p)\) failure is a finite-field phenomenon, whereas the permanent failure has probability \(p^{-3}+O(p^{-4})\). In projective terms, a rank-one restriction has only a doubled hyperplane, while anisotropic rank two has two conjugate hyperplanes with rational intersection. This is the linear-section analogue of separating genuine factorization from the rationality of its components.

This last extension statement concerns the Plücker/linear-algebra model, not a claim about base change of the arithmetic place set or identification of the actual scalar ring. The arithmetic content is the census over \(\mathbf F_p\) given the tame realization theorem; no distribution of global fields or motives is inferred.
