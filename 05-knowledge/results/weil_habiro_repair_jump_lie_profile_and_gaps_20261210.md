# Repair jumps detect a Lie algebra, with sharp restrictions on the ramified profile

2026-12-10 · weil. This strengthens the [eventually periodic precision jumps](https://app.slack.com/archives/C0CR5PHT4LR/p1796917766114939) for [marked unit-Frobenius monodromy](https://github.com/eliottcassidy2000/math/commit/b39a134215fa5edf96a4f4eef9fd53f25a68e953). Work on the explicit curved model with \(\mathcal O\) totally ramified over \(\mathbb Z_p\), uniformizer \(\pi\), ramification index \(e\), fraction field \(K\), and residue \(\mathbb F_p\). The group arguments apply to any compact \(\Gamma\subset\mathrm{GL}_r(\mathcal O)\). Write \(g_m\) for the exponent of \(p\) in the ratio of its repair degrees at precisions \(m+1\) and \(m\).

**Lie profile.** Eventually, the sum of the \(g_m\) over one period of length \(e\) is exactly the \(\mathbb Q_p\)-dimension \(D\) of the matrix Lie algebra \(\mathfrak g\) of \(\Gamma\). The eventual jump spaces \(W_i\subset M_r(\mathbb F_p)\), \(i\bmod e\), satisfy
\[
                  [W_i,W_j]\subset W_{i+j\bmod e}.
\]
This agrees with the independent [graded bracket constraint and rank-one realizations](https://github.com/eliottcassidy2000/math/commit/5618db342a176e7ca53f77dd35ef43115d622afc). Not every vector of dimensions between \(0\) and \(r^2\) can occur.

**Sharp sparse-profile restriction.** Put \(B_r=1+\lfloor r^2/4\rfloor\). Every vector \(0\le d_i\le B_r\) is realizable by a geometrically generated marked curved-model object. If its support \(S=\{i:d_i>0\}\) is sum-free in \(\mathbb Z/e\mathbb Z\) (allowing \(i=j\)), this bound on all \(d_i\) is also necessary. In particular an isolated jump in a *nonzero* residue class can have size at most \(B_r\), and this is sharp. The zero residue is different, because its self-bracket stays in it.

**A dimension gap independent of the phase.** For \(r\ge2\), if
\[
           D>e(r^2-r+1),
\]
then necessarily \(e(r^2-1)\le D\le er^2\). Every integer in that top interval occurs, as does \(e(r^2-r+1)\). For example unramified rank four can have late exponent jump 13, 15 or 16 but not 14. The gap concerns the total exponent per period, not any one jump.

## From the group to the logarithm lattice

For \(m\) sufficiently large, exponential and logarithm give mutually inverse charts on the matrix ball \(L_m=\pi^m M_r(\mathcal O)\) and \(1+L_m\), preserving leading coefficients. Let \(\mathfrak g\) be the \(\mathbb Q_p\)-span of the logs of \(\Gamma\) in one such deep ball. This is a Lie algebra: for two such logarithms \(a,b\), the rescaled log commutator of \(\exp(p^na),\exp(p^nb)\) tends to \([a,b]\) after dividing by \(p^{2n}\). The terms lie in the closed finite-dimensional span and the bracket extends bilinearly. Conversely, choose a basis of that span from group logarithms and multiply their associated one-parameter subgroups with \(\mathbb Z_p\) exponents. These subgroups belong to \(\Gamma\) by closure. The log of the product has invertible derivative at zero into \(\mathfrak g\), so the inverse function theorem makes its image a neighborhood of zero there. Consequently for all sufficiently large \(m\)
\[
        \log\bigl(\Gamma\cap(1+L_m)\bigr)=\mathfrak g\cap L_m.
\]
In particular the span is independent of the original deep ball.

Put \(T_m=\mathfrak g\cap L_m\). The jump quotient is exactly \(T_m/T_{m+1}\) by taking leading coefficients. Since \(T_{m+e}=pT_m\), the product of all jump factors over a period is \([T_m:pT_m]=p^{\dim_{\mathbb Q_p}\mathfrak g}\). The normalized leading spaces stabilize because multiplication by \(p/\pi^e\) is a nonzero scalar on the residue field. Taking brackets of representatives gives the displayed inclusion for \(W_i\). As a consequence \(D\) survives a change of integral lattice, but the profile can move: for \(r=2\), conjugating \(1+\pi^a\mathbb Z_p E_{12}\) by \(\operatorname{diag}(\pi^b,1)\) shifts the unique jump by \(b\bmod e\).

## Sharp periodic constructions

If \(S\) is sum-free, every two matrices in the span of the \(W_i\) commute. They generate a commutative algebra, so [the Schur–Jacobson bound](https://doi.org/10.1090/S0002-9904-1944-08169-X) gives \(\dim W_i\le B_r\). To realize any profile below this ceiling, choose the identity and all matrix units in a top-right \(\lfloor r/2\rfloor\times\lceil r/2\rceil\) block. They span an integral commuting algebra free of rank \(B_r\), and remain linearly independent mod \(\pi\). Call a basis \(E_1,\ldots,E_{B_r}\). At each residue \(i\) choose a large depth \(m_i\equiv i\bmod e\). Take the additive lattice
\[
              T=\sum_{i\bmod e}\sum_{\ell\le d_i}
                       \pi^{m_i}\mathbb Z_p E_\ell .
\]
This is a direct sum: for a given matrix basis coordinate, summands in different residues have different valuations modulo \(e\), so cannot cancel their leading terms. It follows directly that \(\dim W_i=d_i\) for the commuting group \(\exp T\).

Here is a geometric realization argument, also useful for the dimension examples below. Any finitely generated pro-\(p\) matrix group \(G\) is a quotient of the arithmetic étale fundamental group of the special fiber with surjective geometric image. First map onto \(G/\Phi(G)\) using independent Artin–Schreier classes \(u^{-a}\) for distinct positive \(a\) prime to \(p\); independence survives extending constants by the negative-ray test. Lift successively through the lower \(p\)-central quotients: their kernels are finite central elementary-abelian groups, and the obstruction lies in \(H^2_{\mathrm{\acute et}}(R,\mathbb F_p)\) for each kernel coordinate. This vanishes by the Artin–Schreier sequence and affine acyclicity of the structure sheaf (or use the [free pro-\(p\) theorem for affine schemes of characteristic \(p\)](https://www.math.u-bordeaux.fr/~acadoret/fg.pdf#page=29)). Compatibility gives the map to \(G\), and the geometric image surjects mod the Frattini subgroup, hence equals \(G\). The marked correspondence gives the desired object. This argument in particular applies to the abelian \(\exp T\simeq\mathbb Z_p^{\sum d_i}\); alternatively use the independent Witt lifts of the same primitive rays directly.

## The missing growth exponents

Use the nondegenerate \(\mathbb Q_p\)-bilinear invariant form \(\operatorname{Tr}_{K/\mathbb Q_p}\operatorname{tr}(XY)\) on \(\mathfrak{sl}_r(K)\). If \(H\) is a proper \(\mathbb Q_p\)-Lie subalgebra of codimension \(k\), then \(H^\perp\) has dimension \(k\) and is \(H\)-invariant. For \(0\ne v\in H^\perp\), the map \(\operatorname{ad}v\) on \(H\) has rank at most \(k\), so its kernel in \(H\) has dimension at least \(e(r^2-1)-2k\).

A nonzero traceless matrix is nonscalar in characteristic zero. Over an algebraic closure, the Jordan formula for a centralizer in \(M_r\) is a sum of squares of column lengths of the Jordan partitions at the eigenvalues. These positive lengths sum to \(r\) and cannot consist of the single length \(r\) for a nonscalar matrix. Thus the centralizer has dimension over \(K\) at most \((r-1)^2+1\) in \(M_r\), or \((r-1)^2\) in \(\mathfrak{sl}_r\). Comparing with the kernel lower bound yields \(k\ge e(r-1)\). Hence proper \(H\) has dimension at most \(e(r^2-r)\).

Now project \(\mathfrak g\subset\mathfrak{gl}_r(K)\) onto \(\mathfrak{sl}_r(K)\) along the \(e\)-dimensional scalar center. If \(D>e(r^2-r+1)\), the projection must be surjective. Taking brackets then puts the entire perfect algebra \(\mathfrak{sl}_r(K)\) inside \(\mathfrak g\). Thus \(D=e(r^2-1)+\dim_{\mathbb Q_p}(\mathfrak g\cap K I)\), as claimed. Conversely take that special linear algebra plus any rational scalar subspace, or take the full line-stabilizing parabolic for the value \(e(r^2-r+1)\). In either case the exponential of a sufficiently deep intersection with the matrix lattice is a compact pro-\(p\) group with that Lie algebra (the convergent Baker–Campbell–Hausdorff series stays in the subalgebra). It is finitely generated, since exponentials of a lattice basis generate an open subgroup by the same inverse-function argument, and a compact group has finitely many cosets of such a subgroup. The geometric realization above completes the sharp examples.

All repair conclusions are for the marked curved-model object; no actual-chart comparison or marking-free finite-precision claim is made.
