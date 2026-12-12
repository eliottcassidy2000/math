# The local carousel defect price survives overlapping deletion blocks

**Proved.** Fix L. Start with an even antipodal-zero carousel on n vertices, and erase any balanced set of comparisons such that each deleted edge has length at most L in the linear projective order. The deletion graph can be connected across the entire chart; no partition into disjoint short intervals is needed. If b rows gain zeros, the norm loss is
\[
 \Lambda-\|A\|=\frac{\pi}{2n^2}\left(8\sum_{e\ {\rm deleted}}\ell(e)-\sum_i f_i^2\right)+O_L(b/n^3),\qquad
 \Lambda=2\cot(\pi/n),
\]
where \(f_i\) is the signed-chart row sum of the deleted comparisons and \(\ell(e)\) the projective slot length. Consequently the sharp leading lower bound in the bounded-span class is \(2\pi b/n^2\). Exact minimizers of the leading charge are the disjoint adjacent projective squares. This extends the independently obtained [bounded-block](https://github.com/eliottcassidy2000/math/commit/1d8a934e24fb95dc64bab2b5a742ac6bd57e20fd) [price](https://github.com/eliottcassidy2000/math/commit/5e66a0d407de464561dce6034dfe086d289d36bf), not the unrestricted missing-graph bound.

## Rayleigh term and high-mode correction

Work in the switched doubled-transitive chart with unperturbed real skew matrix \(A_0=T_{n/2}\otimes J_2\). Orient the transitive signs positively from the earlier slot to the later slot. Delete the real skew submatrix F, and set \(H_0=iA_0\), \(V=iF\), so the perturbed Hermitian matrix is \(H_0-V\). The top mode is \(v_j=n^{-1/2}\exp(-2\pi i\,j/n)\) on each of the two vertices in slot j, and its eigenvalue is \(\Lambda\). The top eigenvalue is simple and separated from the rest by \(\gg n\): the second positive Fourier eigenvalue is \(2\cot(3\pi/n)\) when present. The same phase convention gives
\[
 \alpha=\langle v,Vv\rangle=\frac2n\sum_e\sin(2\pi\ell(e)/n)
       =\frac{4\pi}{n^2}\sum_e\ell(e)+O_L(b/n^4).
\]
Since \(\|V\|=O_L(1)\), the controlling gap stays of order n and the positive top eigenvalue remains the norm (the skew spectrum is symmetric). Let \(Q_v=I-vv^*\) and \(w=Q_v Vv\). The scalar Schur complement along v yields exactly
\[
 \lambda=\Lambda-\alpha+
   \big\langle w,(\lambda-Q_v(H_0-V)Q_v)^{-1}w\big\rangle ,
\]
where the inverse acts on the orthogonal complement. Replacing that inverse by \(R=(\Lambda-Q_vH_0 Q_v)^{-1}\) costs \(O_L(\|w\|^2/n^2)\), by the resolvent identity and \(|\lambda-\Lambda|=O_L(1)\).

The key localization is
\[
 \|Vv\|=O_L(\sqrt{b/n}), \qquad
 \|H_0 Vv\|=O_L(\sqrt{b/n}).
\]
The first bound follows because V has O_L(1) nonzero entries in each of b rows. For the second, write each row of \(H_0 Vv\) as a sum over deleted edges. For an edge whose interval does not contain that row's slot, the two signs in H₀ agree, so its contribution has magnitude \(|v_j-v_k|=O_L(n^{-3/2})\). The sum of such terms over all rows has norm \(O_L(b/n)\). Only \(O_L(b)\) rows lie in any deleted interval, and each lies in only \(O_L(1)\) intervals since every edge has bounded span. These local contributions have norm \(O_L(\sqrt{b/n})\). The first term is no larger because b≤n. Projection gives the same bound on \(H_0w\), since \(\|\Lambda\alpha v\|=O_L(b/n)\).

On the complement, \(\|(R-\Lambda^{-1})w\|\ll n^{-2}\|H_0w\|\). Therefore the scalar correction is \(\|w\|^2/\Lambda+O_L(b/n^3)\): local deleted flow mostly reads the modes where this resolvent is the constant \(1/\Lambda\). Now \( (Vv)_i = i f_i v_i+O_L(n^{-3/2})\) in an affected row and is zero elsewhere, again by bounded span. It follows that \(\|w\|^2=n^{-1}\sum_i f_i^2+O_L(b/n^2)\), including the removal of \(\alpha v\). With \(\Lambda=2n/\pi+O(n^{-1})\), subtract the correction from the Rayleigh loss to get the formula.

## Why this really allows overlap

Balance implies deletion degree at least two at each affected vertex. The rowwise length inequality from the bounded-block proof uses only the two available endpoints per slot, not a block decomposition: if a row deletes a comparisons to the right and c to the left, then counting edge lengths at both ends gives cost at least \(2ac+2(a+c)\) for that row. Summing gives \(4b\), with equality forcing the previously identified squares.

For a connected example, erase all four cross edges between *each* successive pair of slots, for the entire linear projective order. Every local square is a physical directed cycle, and their edge sets are disjoint even though successive squares share both vertices of a pair. Their union is connected over \(m=n/2\) slots and has no bounded-block partition. The b=n row losses vanish at interior slots and are ±2 at the four end vertices. Then the exact charge is \(32(m-1)-16=16n-48\), and the spectral loss is \(8\pi/n+O(n^{-2})\). At the cheaper extreme, the disjoint-square construction still gives the exact limiting lower coefficient.
