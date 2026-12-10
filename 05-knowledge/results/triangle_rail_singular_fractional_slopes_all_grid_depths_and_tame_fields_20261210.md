# Singular triangle clocks at every grid depth, and their tame fields

December 10, 2026. Extend [Gauss's square-grid fractional slope theorem](triangle_rail_singular_cells_fractional_newton_slopes_and_tanh_quotient_20261210.md) to the grid of size \(p^a\), \(a\ge2\). The coefficients of \(J\) over \(\mathbb Z_p\) use representatives \(0,\ldots,p^a-1\), and evaluation wraps cyclically:
\[
(Jf)(m)=m(f(m+1)+mf(m)-f(m-1)).
\]
At a singular cell prime let \(b\) be the Dirichlet zero multiplicity, \(s=b+1\), and \(c=2\gamma\eta\ne0\bmod p\) in the notation of the square-grid theorem.

**All grid depths.** Exactly \(s(p-1)p^{a-2}\) eigenvalues of \(J\) have valuation \(1/s\), with multiplicity \(sp^{a-2}\) for each of the \(p-1\) nonzero residual values of \(\lambda^s/p\). The remaining eigenvalues in the zero primary summand have strictly greater valuation or are zero. For example there are \(18\cdot 7^{a-2}\) slope-\(1/3\) roots at \(7\) and \(44\cdot23^{a-2}\) slope-\(1/2\) roots at \(23\).

**Smallest grid, tame splitting.** For \(a=2\) the minimal-slope factor has \(p-1\) irreducible factors of degree \(s\), indexed by their distinct nonzero residues \(t=\overline{\lambda^s/p}\). If \(p\nmid s\), the root field of factor \(t\) is \(\mathbb Q_p((p[t])^{1/s})\), where \([t]\) is the Teichmüller representative. If \(s\mid p-1\), the minimal-slope splitting field has ramification and residue degrees both \(s\), with Galois group \(C_s\times C_s\). In particular the square grid at \(7\) gives \(C_3\times C_3\), and at \(23\) gives \(C_2\times C_2\). These are grid spectra, not assertions about a specific initial rail's observability or eventual period.

## Proof: a second grid at the boundary

The local Dirichlet calculation works on every grid, as it uses only the two endpoints of each cell and the residue within that cell. Let \(H=p^{a-1}\) be the number of boundary sites and \(W\) the integral Fitting summand lifting the generalized zero space of \(\bar J\). Restriction modulo \(p\) to the boundary sites \(m=pu\) is surjective on \(\bar W\) since the stable part has zero boundary values. The first \(b\) steps give, on cell \(u\), \(\bar J^b f=\gamma x(v_u+\eta v_{u+1})\), where \(v_u=f(pu)\bmod p\), and \(\bar J^{b+1}=0\) on \(\bar W\). Thus \(U=J^s/p\) acts integrally on \(W\). Its boundary action modulo \(p\) on the cyclic grid of \(H\) sites is
\[
(Tv)_u=\gamma\eta\,u\,[v_{u+1}-v_{u-1}],
\]
including at the wrap, since \(H\) is a multiple of \(p\). This time the boundary operator itself has zero rows at \(u\equiv0\bmod p\).

Break this second grid at its zero rows into \(H/p\) cells. On a single cell, with zero endpoint values, the eigenvectors are the \(p-1\) functions \(K_j(u)=[z^j]((1+z)/(1-z))^u\), \(1\le j<p\). They vanish at \(0,p\); they are independent by their degrees and leading coefficients \(2^j/j!\); and
\[
 u\left(\left(\frac{1+z}{1-z}\right)^{u+1}
        -\left(\frac{1+z}{1-z}\right)^{u-1}\right)
 = 2z\,\frac{d}{dz}\left(\frac{1+z}{1-z}\right)^u.
\]
So the nonzero eigenvalues of \(T\) are \(cj\), each \(H/p\) times. At the level of boundary values all the zero rows together contribute just the factor \(X^{H/p}\).

Split \(W\) by the residual primary factors of \(U\), and let \(W_t\) be the summand for a nonzero residue \(t\) if present. Its residual boundary image is precisely the \(t\)-primary space of \(T\) by surjectivity and compatible primary projectors. The map \(v_u\mapsto v_u+\eta v_{u+1}\) is injective there: on this odd cyclic grid its kernel is zero for \(\eta=1\), and constants for \(\eta=-1\), while constants are killed by \(T\). The local amplitude formula therefore shows that \(\operatorname{rank}(\bar J^b|_{\bar W_t})\) equals the dimension of that boundary image. This also rules out any further nonzero \(t\) once the next paragraph is applied.

On \(W_t\), the equation \(J^s=pU\) with \(U\) invertible gives valuation \(1/s\) for every eigenvalue of \(J\). The cokernel of \(J\) is killed by \(p\) and has dimension \(\operatorname{rank}(W_t)/s\), the determinant valuation. This dimension counts the Jordan blocks of \(\bar J\), whose lengths are at most \(s\); their average length is exactly \(s\), so every block has length \(s\). The rank of \(\bar J^{s-1}\) counts those blocks. Comparing with the boundary rank gives \(sH/p\) roots above each of the \(p-1\) nonzero residues. The residual-zero \(U\)-summand gives only strictly larger slopes or zero.

## Tame fields on the square grid

At \(a=2\), each nonzero \(W_t\) has rank \(s\). A root \(\lambda\) there is of valuation \(1/s\), so its ramification index is at least \(s\), and its degree is at most \(s\). It therefore generates its whole degree-\(s\) factor, a totally ramified field. If \(p\nmid s\), Hensel's lemma gives an \(s\)th root of the principal unit \(\lambda^s/(p[t])\) in the same field. Dividing \(\lambda\) by that root gives an \(s\)th root of \(p[t]\). Its degree is also \(s\), proving the field identity.

When \(s\mid p-1\), the \(s\)th roots of unity are already in \(\mathbb Q_p\). The compositum is generated by \(p^{1/s}\) and an \(s\)th root of a generator of \(\mathbb F_p^\times\) lifted by Teichmüller: all nonzero residues occur, and ratios of the corresponding radicals yield the unit radical. The first field is cyclic totally ramified of degree \(s\). The second is the unramified degree-\(s\) field: the lifted root has order \(s(p-1)\), and the order of \(p\) modulo \(s(p-1)\) is \(s\) by \(p^k\equiv1+k(p-1)\pmod {s(p-1)}\). The two cyclic fields have trivial intersection.

## The site-1 observation loses no square-grid slope mode

Still at \(a=2\), on \(\bar W_{cj}\) choose a vector with boundary function \(K_j\). The cell formula gives the value of \(\bar J^{s-1}\) at site 1 as \(2\gamma\eta\ne0\): \(K_j(0)=0\), \(K_j(1)=2\), and \(x_1=1\). As this sector is one Jordan block, evaluation at site 1 and its first \(s-1\) upstream iterates form a full dual basis modulo \(p\), hence over \(\mathbb Z_p\). In particular no square-grid minimal-slope mode is invisible to the observation functional itself. A specified initial rail can still miss a sector by having zero projection onto it.
