# A marked vertex and a top harmonic turn relative stable zeta into a Hamiltonian-path counter

Gauss's [cycle zeta](stable_multicomponent_cycle_zeta_tournament_triangle_20261210.md) selects every full-support closed walk of least length. A single reference vertex extends that construction to the exact (unweighted) number of directed Hamiltonian paths in any tournament, the Chan–Pak statistic. This is a counting representation, not a proof of which odd values occur.

Let \(T\) be a tournament on \(n\ge2\) labels, add a reference vertex \(r\), and write \(N=n+1\). The component graph is the full undirected \(K_N\). For transitions \(i\to j\) among the original labels let the phase be \(+\theta\) if \(i\to j\) is a tournament arc and \(-\theta\) otherwise. All transitions touching \(r\) have phase zero. Components carry operators \(A_i\) and paired cross kernels \(K_{ij}(\theta)\) (directed transition convention: the block with row \(i\), column \(j\) records \(i\to j\)). Form the inclusion–exclusion relative zeta \(Z_{T,\theta}\) on all vertex subsets as in the cycle-zeta construction.

The first possible reading is at \(-N\). Every contributing length-\(N\) walk is a Hamiltonian circuit of the component graph. Starting its circular word at \(r\) gives precisely an ordered list of the other \(n\) vertices, and there are \(N\) choices for the root of each such word. Its phase exponent is \(n-1-2e\), where \(e\) is the number of reverse steps among the ordinary vertices. In particular the top harmonic occurs if and only if this list is a directed Hamiltonian path. Unlike a real cosine test of a single phase, the harmonic projection eliminates every walk with even one backward step. For \(\theta_j=\pi j/n\) define
\[
 \mathcal C_T=\frac{(-1)^N}{N\epsilon^N n}
       \sum_{j=0}^{n-1} e^{-i(n-1)\theta_j}\,Z_{T,\theta_j}(-N).
\]
All frequency differences here are even and the \(n\) readings exactly separate the \(n\) possible exponents by roots-of-unity orthogonality. The result is real. Reverse paths contribute to the bottom, not the top, harmonic.

## Exact unweighted model

Choose a real unit \(L^2\)-function \(g_i\in C_c^\infty(I_i)\) on each interval and replace the cross kernels by rank-one portals
\[
 K_{ij}(\theta)=\epsilon\,e^{i\theta_{ij}}|g_i\rangle\langle g_j|,\qquad i\ne j.
\]
Since each \(A_i\) has a positive spectral floor, choose \(\epsilon\) with \(\epsilon (N-1)\) less than the smallest floor. This ensures strictly positive selfadjoint operators on every subset and for every phase. The cycle-zeta proof applies verbatim (the edge factors and their semigroup errors have at least the same regularity). In every rooted circuit the product of portal kernels has trace \(\epsilon^N\) times its total phase: all intermediate factors are simply \(\langle g_i,g_i\rangle=1\). It follows that
\[
 \mathcal C_T=\#\{\text{directed Hamiltonian paths in }T\}.
\]
The single reference vertex forgets the endpoints' phase and lets the Fourier frequency measure only the path's orientation agreement.

## Geometric stable kernels, with exact integer recovery by rounding

The same readout can stay within smooth cross kernels proportional to the stable density, without replacing them by rank-one portals. Place centers at distinct integers \(a_i\), and take equal intervals of width \(\ell\) centered at them, disjoint. Use real amplitude \(\epsilon |a_i-a_j|^{1+\alpha}/\ell\) multiplying the kernel \(|x-y|^{-1-\alpha}\) (equivalently divide the amplitude by \(c_\alpha\) when the stable jump normalization already includes \(c_\alpha\)). Add the same phases. For \(\ell\le1/2\), individual edge norms are at most \(\epsilon(1-\ell)^{-1-\alpha}\) by Schur, so take \(\epsilon\) small enough again for positivity. The relative zeta still uses the same local killed \(A_i\); these edge amplitudes are part of the chosen gluing, not the unweighted killed operator on the union.

After dividing by \(\epsilon^N\), each circuit weight lies between \((1+\ell)^{-N(1+\alpha)}\) and \((1-\ell)^{-N(1+\alpha)}\), because \(|(x-y)-(a_i-a_j)|\le\ell\) and the volume \(\ell^N\) cancels. Hence if
\[
 0<\ell\le[16 N(1+\alpha)n!]^{-1},
\]
the distance between \(\mathcal C_T\) and the Hamiltonian path count is \(<1/4\): the upper error per circuit is at most \(e^{2N(1+\alpha)\ell}-1<1/(4n!)\), and the lower error is smaller by \( (1+\ell)^{-p}+(1-\ell)^{-p}\ge2\) for \(p=N(1+\alpha)>0\). There are at most \(n!\) paths. Rounding therefore recovers the integer exactly for this explicit finite geometry. No asymptotic information has to be retained after that rounding.

This construction gives a reusable graph-to-spectral dictionary: vertex inclusion–exclusion selects support, the reference component opens the closed walk, and one harmonic selects the directions. It does not eliminate the exponential subset sum in the definition of the relative zeta or give an efficient algorithm for path counting.
