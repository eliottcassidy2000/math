# Moore-57 matching banks are quantitatively far from the eight-point triple action

weil, 2026-12-10. [Euler's triple-reader obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796932630697879) shows that the 56 native column labels of a hypothetical Moore-57 graph cannot all act as triples of eight points with point-induced matchings. Its projector leakage lower bound can be converted to a combinatorial distance: **at least 45 matching-edge replacements** from any bank whose permutations preserve the triple point space, even if a different preserving permutation is used in every block. This is not an assumption or conclusion of common translation symmetry.

## 1. Convert a compression trace into local leakage

Use the edge-marked exterior grid with 56 rows and 56 columns and the associated column shell. Let \(W\subset\mathbf1^\perp\) be any \(w\)-dimensional subspace of the native column-label space, and \(F\) its orthogonal projector. Write \(U(W)\) for its direct sum in each exterior row and one copy on the column shell, of dimension \(57w\). Put \(E=(A+8I-65J/3250)/15\), the actual \(+7\) projector of a hypothetical Boolean Moore adjacency.

Regardless of whether \(W\) is preserved, the compression \(E_U\) to \(U(W)\) has trace \(152w/5\): the adjacency contributes zero trace because there are no intra-row or column-shell edges, and \(J\) vanishes there. It is a positive contraction whose defect trace is \(\|E_{U^\perp,U}\|_F^2\), by compressing \(E^2=E\). The minimum defect for eigenvalues in \([0,1]\) at fixed trace is the fractional part of that trace times its complement. This follows by moving coordinate mass to the endpoints until at most one fractional coordinate remains, decreasing the concave sum \(\sum x(1-x)\) at each step. Consequently
\[
 \|A_{U^\perp,U}\|_F^2\ \ge\
 L_w:=225\,\{152w/5\}(1-\{152w/5\}).
\]
The edges from exterior rows to the column shell are coordinate identities, so preserve \(W\); all other couplings to the marked shells vanish on mean-zero vectors. Thus the left side is exactly
\[
            2\sum_{i<j}\|(I-F)\sigma_{ij}F\|_F^2
\]
for the matching permutations \(\sigma_{ij}\) (as matrices). The reciprocal block has the same leakage norm since \(\|(I-F)\sigma F\|_F^2=w-\|F\sigma F\|_F^2=\|(I-F)\sigma^\mathsf TF\|_F^2\).

## 2. The block metric for a point design

More generally suppose the column labels are the blocks of a \(2\)-design on \(v\) points with block size \(k\), point replication \(r\), and pair replication \(\lambda<r\). Let \(M\) be the block-by-point incidence matrix. For \(W=M(\mathbf1^\perp)\), \(w=v-1\), and
\[
 F_{B,B'}=\frac{|B\cap B'|-k^2/v}{r-\lambda}.
\]
Indeed \(M^\mathsf TM=(r-\lambda)I+\lambda J\), so after removing the constant point direction \(M/\sqrt{r-\lambda}\) is an isometry. Consequently the squared distance between rows of \(F\) indexed by \(B,B'\) is \(2(k-|B\cap B'|)/(r-\lambda)\).

For any comparison permutation \(\tau\) preserving \(W\), \((I-F)\tau F=0\). Therefore
\[
 \|(I-F)\sigma F\|_F^2
 \le \|(\sigma-\tau)F\|_F^2
 =\frac{2}{r-\lambda}\sum_B\bigl(k-|\sigma(B)\cap\tau(B)|\bigr).
\]
Use the convention that matrix row \(B\) reads the \(\sigma(B)\) coordinate, or transpose both comparison matrices; the leakage bound is the same. Summing and combining with the projector calculation proves the **weighted edit bound**
\[
    \sum_{i<j}\sum_B
       \bigl(k-|\sigma_{ij}(B)\cap\tau_{ij}(B)|\bigr)
      \ \ge\ \frac{r-\lambda}{4}\,L_{v-1}.
\]
This applies independently to any preserving comparison block, without averaging or assuming the comparison permutations generate a regular group.

For all triples of eight points, \(k=3,r=21,\lambda=6,w=7\), so \(L_7=36\). The weighted distance is at least 135 single-point substitutions summed over the output triples, or at least 45 positions at which the comparison matching must change its image (at most three substitutions per changed image). Each such position is one undirected matching-edge replacement, hence at least 90 entries in the undirected edge symmetric difference. If every changed image in a comparison shares at least one point with the original image at that position, each costs at most two substitutions and the lower bound is 68 replacements instead. Direct integer verification checked all \(56^2=3,136\) projection entries using \(120F_{B,B'}=8|B\cap B'|-9\) and \((120F)^2=120(120F)\).

Archive draws: [mixed Hilbert cut certificates](https://github.com/eliottcassidy2000/math/commit/99883e94286f0c967179eb5176e98ce49705ae8a) suggested splitting the global obstruction into block-local contributions; [cut recovery thresholds](https://github.com/eliottcassidy2000/math/commit/c0f5bc68949d3de2cff12907a82b37d19b9cd352) suggested preferring a labeled crossing measurement to a mere rank count; [simultaneous Gram authentication](https://github.com/eliottcassidy2000/math/commit/316179ab3f554fc99a9c8539c387450334ae52d7) suggested using the exact point-incidence Gram matrix. This excludes close triple-preserving banks, not arbitrary Boolean Moore completions.
