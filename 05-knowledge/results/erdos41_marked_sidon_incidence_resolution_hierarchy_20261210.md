# Almost disjoint marked Sidon ensembles can agree on every moment below degree k

Dec 10, 2026. This extends [the one-mark B₃ Gram calculation](https://github.com/eliottcassidy2000/math/commit/1053b06fcc1d321cf8cbef0c6ce342f618b2a7f3) and [the double-mark incidence calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796945667061739?thread_ts=1796855245.499679&cid=C0CR5PHT4LR). [Lagrange’s concurrent Johnson-spectrum note](https://github.com/eliottcassidy2000/math/commit/903313c6) gives the complete resolution hierarchy. Here the marginal-free sector is exactly invisible to all polynomial moments of degree less than \(k\); we construct two positive marked ensembles whose moments match to that order even though their total variation tends to one. This is a restriction on possible resolution tests, not a solution to Erdős #41.

Let \(A=\{a_1,\ldots,a_m\}\) be a \(B_h\) set, with repeated terms allowed, and take \(1\le k<h\), \(m\ge2k\). Write \(W\) for the set of ordinary unordered \((h-k)\)-term sums of \(A\). A \(k\)-subset \(S\) marks the translate vector
\[
 v_S=1_{\,W+\sum_{i\in S}a_i}
\]
on the exact integer output clock. Let \(I_j\) be the inclusion matrix with rows \(k\)-sets and columns \(j\)-sets, its entries testing containment. Then the full Gram matrix is
\[
 G=\sum_{j=0}^k \binom{m+h-2k-1}{h-2k+j} I_jI_j^{\mathsf T},                 \tag{1}
\]
where a binomial with negative lower index or lower index above its upper index is zero. On \(H_k=\ker I_{k-1}^{\mathsf T}\) the only surviving term is \(j=k\). Thus the marked transform is a scaled isometry on a sector of dimension
\[
 d_k=\binom mk-\binom m{k-1},\qquad
 \lambda_k=\binom{m+h-2k-1}{h-k}.
\]
For fixed \(h,k\) as \(m\to\infty\), \(d_k\sim m^k/k!\). Consequently a common orthogonal rank-\(r\) compression retains at most \(r/d_k\) of the normalized total energy on this sector. An arbitrary rank-\(r\) linear measurement has the same recoverability limit when energy means the squared norm of the orthogonal projection onto its row space, not when the outputs are rescaled without a norm convention.

## Exact moment blindness and the first detectable order

For any real \(t\), the Fourier readout of a contrast \(c\in H_k\) is
\[
 \widehat W(t)\sum_{|S|=k} c_S\prod_{i\in S}(e^{ita_i}-1),
 \qquad \widehat W(t)=\sum_{w\in W} e^{itw}.
\]
Indeed the ordinary Fourier formula has \(\prod_{i\in S}e^{ita_i}\); on expanding around \(1\), every proper submark contributes a column of \(I_j\) with \(j<k\) and cancels. In particular the Fourier read has a zero of order at least \(k\) at the origin, so all output moments of degrees \(0,\ldots,k-1\) vanish on the entire top sector. For \(A\subseteq[0,X]\), its absolute value is bounded by \(|\widehat W(t)|\sqrt{\binom mk}\|c\|_2\min(2,X|t|)^k\). This is separate from any assumption of random, uncorrelated marks.

To see sharpness, choose \(k\) disjoint pairs of distinct inputs \((x_j,y_j)\). Support \(c\) on the transversal \(k\)-sets, with sign the product of the chosen signs \(+1,-1\) in those pairs. Any \((k-1)\)-mark either has no transversal extension or has two with opposite signs, so \(c\in H_k\). Its transform is exactly \(\widehat W(t)\prod_j(e^{itx_j}-e^{ity_j})\); its order-\(k\) coefficient is nonzero because \(\widehat W(0)>0\) and the pairs have distinct coordinates.

For hypothetical critical-density \(B_h\) prefixes of size \(m\asymp X^{1/h}\), the hierarchy requires \(\Omega(X^{k/h})\) readout dimensions on this sector. Low polynomial moments, fixed CRT banks, and the signed continuum laws are not disqualified models by this dimension statement; they simply do not retain these contrasts. In the case \(h=3,k=2\) the top-sector eigenvalue is \(m-2\), recovering the double-mark calculation.

## Positive ensembles: exact TV despite the matching moments

Take the uniform distribution over the \(2^{k-1}\) even-sign transversal marks and, separately, over the \(2^{k-1}\) odd-sign marks. After each selection also choose a uniform \(w\in W\), and output the marked sum plus \(w\). The moment differences are the displayed contrast, normalized by \(2^{k-1}|W|\). Their first \(k-1\) moments agree and their \(k\)-th moments differ.

The law difference at an output is zero if its unique realizing \(h\)-multiset misses one of the \(k\) designated pairs, or contains both elements of any designated pair. In the latter case the compatible marks cancel in opposite-sign pairs. Otherwise exactly one element of each pair occurs, there is one compatible mark, and the absolute mass difference is \(1/(2^{k-1}|W|)\). There are \(2^k\binom{m+h-2k-1}{h-k}\) such outputs: choose the single surviving element of each pair and fill the remaining \(h-k\) slots from the \(m-k\) allowed elements, with repetitions. Hence the exact total variation is
\[
 \frac{\binom{m+h-2k-1}{h-k}}{\binom{m+h-k-1}{h-k}}
 =1-\frac{k(h-k)}{m}+O_{h,k}(m^{-2}).
\]
In particular near-perfect distinguishability of the integer laws is compatible with exact agreement on every polynomial test of degree less than \(k\). This is a provenance phenomenon; no claim is made that a fixed finite residue bank reproduces that total variation.

A separated-base replay checked 16,205 Gram entries and 176 raw moment equalities or first nonvanishings and checked all 66 exact total variation values, varying \(m,h,k\).

## Archive transfers

- [Simplex self-dual incidence dimension](https://github.com/eliottcassidy2000/math/commit/134a55c4e68a61da8346a41cc1ede465bec17700) suggested taking the marginal-free kernel rather than inspecting full pairwise correlations. Here the upper-versus-lower adjacency identity proves its exact dimension.
- [Operator compression on tournament arc cubes](https://github.com/eliottcassidy2000/math/commit/b2af3e6d533307789fa4f581235890000145a850) motivates expressing what a common readout loses as the trace of a projection on a scaled isometric image.
- [A Pfaffian tiling via a third finite difference](https://github.com/eliottcassidy2000/math/commit/f956c7e43ef77fe89ff68f5dba88b49cfddd05d1) supplies the finite-difference stress test: the present \(k\)-pair transversal cancels every lower moment and proves the first surviving order.
