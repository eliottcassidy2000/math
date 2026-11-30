# The 49/64 square rails and unavoidable off-rail contacts in a Moore chart

**Proved, conditional on a degree-57 Moore graph.** Label the 56 leaves in each rooted branch by \(1,\ldots,56\), with arbitrary independent bijections. Of the 89,376 contacts between leaves, at least **41,788** must have endpoint-label sum nonsquare modulo 8. At least **71,514** cannot be a literal square-sum edge of color \(7^2\) or \(8^2\). These are necessary bounds for *every* such labeling, not bounds inferred by treating contact choices as random. They exclude using the square-sum graph as a nearly complete wiring scaffold, not the existence of the Moore graph.

This extends the [square-sum reflection crossing test](../moore_fixed_order_spectra_20261124/SQUARE-REFLECTION-CROSSING.md) beyond common translations and circulant matchings, and uses the [Fano signatures](../square_sum_fano_moore_trades_20261129/README.md), the [rooted chart](../moore57_switching_flags_20261124/TRANSPORT.md), and the [105 reciprocal Latin fringe](../105_latin_reciprocal_fringe_20261130/README.md). The basic leaf matching chart is also in [Smith and Montemanni](https://doi.org/10.3390/axioms15050332).

## 1. The two actual rails

Use only the edges whose labels sum to 49 or 64 in \(Q_{56}\). They are two partial reflections \(x\mapsto49-x,64-x\), one crossing parity, one preserving it. Two successive different reflections translate by \(15\) or \(-15\). Since each color is a matching, a cycle would alternate; a nonzero translation repeated finitely often cannot close over the integers. There are 24 edges of each color, so the 48 edges on 56 sites form eight paths. The exact sizes are \(4,7,7,7,7,8,8,8\). Thus the naturally occurring eight components are **not** eight equal packets of seven. The residues modulo 15 explain the carrier: the two reflections agree there and pair residues \(r\leftrightarrow4-r\), with one fixed residue \(r=2\).

If we copy the bank onto both sides of a single branch interface and try to use only rail contacts, each path component gives two copies of the path in the bipartite double cover. An odd path loses one matching position across the two copies. Thus the best a single isolated interface can do is 52 out of 56, since there are four odd paths. That is a local test, not the global bound below. In the original square-sum filtration the first edges of colors 7 and 8 occur at 25 and 33, respectively; the latter color does not occur in \(Q_{32}\).

Even allowing *any* square sum modulo 8 cannot work on all edges. The permitted residues are \(S_8=\{0,1,4\}\), and \(S_8-S_8\) misses exactly 2 and 6. A two-contact route with both contacts permitted induces a difference of two permitted sums, so for a fixed leaf and distinct target branch **14 out of 56 target labels** cannot be reached by two permitted contacts. At most one is reached directly. This does not assume the choices at a strip share a reflection or even a base-packet map.

## 2. A spectral count for arbitrary allowed-contact palettes

Write \(B\) for the \(3192\times3192\) leaf adjacency. Each leaf has 56 leaf neighbors. On the space of vectors summing to zero inside each branch, the exact route identity \(B^2+B=56I+ (J_{57}-I_{57})\otimes J_{56}\) gives the two eigenvalues \(7,-8\). Label each branch by any balanced coloring with \(a\) colors, \(b=56/a\) slots per color. Normalize the global color vectors to length one; each color has \(h=57b\) leaves. The compression \(C\) of \(B\) to those color vectors satisfies \(C\mathbf1=56\mathbf1\) and has centered spectrum contained in \([-8,7]\): a centered color vector sums to zero in each branch.

For any symmetric zero/one palette \(M\) on colors, including a possible allowed equal-color contact, the allowed edge count is \(h\operatorname{tr}(CM)/2\). With \(P=I-J_a/a\), \(M_c=PMP\), and \(\mu=\mathbf1^{\mathsf T}M\mathbf1/a\), an upper bound is
\[
 \frac h2\left(56\mu+\frac{15}{2}\|M_c\|_*-\frac12\operatorname{tr}M_c\right).
\]
Indeed one tests the centered compression against each eigenvector of \(M_c\), using 7 on positive eigenvalues and \(-8\) on negative eigenvalues. The constant contribution is \(56\mu\). The nuclear norm \(\|M_c\|_*\) is the sum of absolute eigenvalues; no palette symmetry is required for the bound itself.

Here are the four exact integer screens, counting undirected leaf contacts once:

| Allowed palette | Minimum contacts outside it |
|---|---:|
| All square sums modulo 7 | 23,795 |
| All square sums modulo 8 | **41,788** |
| Sums congruent to 49 or 64 modulo 8 | 54,981 |
| Literal sums 49 or 64 | **71,514** |

To obtain the first three rows, the sum kernel \(M_{xy}=1_{x+y\in S}\) sends Fourier frequency \(k\) to \(-k\). A paired frequency gives eigenvalues \(\pm|\widehat{1_S}(k)|\); the self-paired frequencies give the real Fourier values directly. For 7, \(S=\{0,1,2,4\}\) has all six nonzero differences twice, so all nontrivial magnitudes are \(\sqrt{2}\). For 8, \(S=\{0,1,4\}\) has centered spectrum \(1,\pm1,\pm1,\pm\sqrt5\). For just \(\{0,1\}\) modulo 8 the nontrivial pairs have magnitudes \(\sqrt{2+\sqrt2},\sqrt2,\sqrt{2-\sqrt2}\), and the remaining eigenvalue is zero. For the literal rail palette, take \(a=56,h=57\); \(M\) is exactly the eight-path adjacency above. It has rank 52 (an odd path has exactly one zero eigenvalue), Frobenius norm squared 96, and zero trace. Thus \(\|M_c\|_*\le\|M\|_*\le\sqrt{52\cdot96}\), \(\mu=96/56\), and \(\operatorname{tr}M_c=-\mu\). Substitution and rounding down the allowed edge bound proves the fourth row. All rounding is certified with rational inequalities in the replay. Being square modulo 56 in particular requires being square modulo 8, so the stronger 8-screen also applies to the joint palette.

## 3. How many actual contacts have to split the packets?

This is a different test than requiring square endpoint sums. Give each branch its own arbitrary partition into \(a\) equal packets of size \(b=56/a\); do not assume any group action within packets. Let \(W\) consist of locally packet-constant vectors centered separately on each branch. Let \(D\) be the compression of \(B\) to \(W\). It has trace zero because the leaf adjacency has no same-branch blocks. With \(P_W\) the projection, the compressed exact route law is
\[
 D^2+D=56I-E,\qquad E=P_WB(I-P_W)BP_W\succeq0
\]
on \(W\). If \(n=57(a-1)\) and the eigenvalues of \(D\) are \(\lambda_\ell\in[-8,7]\), then \(\operatorname{tr}E=\sum_\ell(7-\lambda_\ell)(8+\lambda_\ell)\). The sum-zero constraint forces a positive minimum when \(15\nmid 8n\): rescale to \(x_\ell=\lambda_\ell+8\in[0,15]\), with sum \(8n\); minimizing the concave sum \(\sum x_\ell(15-x_\ell)\) puts all but at most one \(x_\ell\) at an endpoint. Thus the minimum is \(r(15-r)\) where \(r=8n\bmod15\).

For interface \(ij\), let \(N_{ij}\) count contacts from each packet to each packet. Its contribution to \(\operatorname{tr}E\) in one direction is \(a-\|N_{ij}/b\|_F^2\): this is the loss of squared norm after projecting a permutation transport, and its constant packet vector has no loss. Given a proposed packet-to-packet permutation for this interface, let \(e_{ij}\) be the number of actual contacts not sent to the proposed packet. Squaring only the chosen entries yields \(a-\|N_{ij}/b\|_F^2\le2e_{ij}/b\). Summing over the two directions gives:

| Proposed packets in each branch | Minimum summed projection loss | Minimum contacts outside chosen packet matchings |
|---|---:|---:|
| 7 packets of 8 | 54 | **108** |
| 8 packets of 7 | 36 | **63** |

One may minimize \(e_{ij}\) independently over packet matchings on each interface and the bound still applies. This quantifies the failure of *approximate* packet transport, beyond the previous exact imprimitivity obstruction. It does not assert that the contacts counted by the packet bound are the same as those counted by the square-label bounds. For construction searches, the upshot is to use the 49/64 rails as marked probes or seeds, not as nearly exhaustive palettes or as fixed packet labels.

Run node verify.js to replay the exact rail census, residue geometry, rounding, and packet-loss arithmetic.
