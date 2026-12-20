# Second-order selector odds when the Poisson curvature vanishes

For \(r\) uniform distinct omissions among \(N\) sites with a \(K\)-site core, let \(f_j\in[0,1]\) be an arbitrary success fraction conditional on \(j\) distinct core omissions. This includes a forbidden-hyperedge selector, not just pair selectors. Let \(P\) be the finite success probability and \(F(\lambda)=\mathbb E f_Z\) for \(Z\sim{\rm Pois}(\lambda)\), \(\lambda=rK/N\). Extend \(f_j\) boundedly beyond \(K\). Put \(A=1/r+1/K-1/N\), \(B=1/r^2+1/K^2-1/N^2\).

In addition to the [first signed correction using distinct labels](https://github.com/eliottcassidy2000/math/blob/a47e96f1de8bbe90d2878688ec43729eeb2d1c6a/research/nemenyi-selector-signed-fixed-quota-curvature.md), the next order is
\[
P=F-\tfrac12 A\lambda^2 F''
  +\tfrac18 A^2\lambda^4 F^{(4)}
  +(\tfrac12A^2-\tfrac16B)\lambda^3 F'''
  +\tfrac14(A^2-B)\lambda^2 F''
  +E.
\]
If \(1\le\min(r,K)\le N/2\), then \(|E|\le 5A^3 e^{2\lambda}\mathbb E\binom{Y}{2}^3\), \(Y\sim{\rm Pois}(2\lambda)\). Thus after the \(1/N\) term, the critical-window error is \(O(N^{-3/2})\), uniform over the underlying family of allowed subsets.

**Proof.** Put \(S_m(j)=\sum_{i=0}^{j-1}i^m\). Normalize the hypergeometric factorial moment by \(\lambda^j\); it equals the product of \(1-\delta_i\) over \(i<j\), with
\[
\delta_i=iA-\frac{i^2 u}{1-i/N},\qquad
u=(1/r-1/N)(1/K-1/N)
\]
through the first zero factor, and is zero above. In this range \(0\le\delta_i\le iA\), \(u\le A^2\) and \(1-i/N\ge1/2\). The first two Bonferroni terms give the approximation \(1-\sum\delta_i+\sum_{i<k}\delta_i\delta_k\) with error at most \(A^3 S_1^3/6\). Replacing \(\sum\delta_i\) by \(AS_1-uS_2\) costs at most \(2A^3 S_3\); replacing the pair sum by \(A^2(S_1^2-S_2)/2\) costs at most \(2A^3 S_1S_2\), by comparing each factor with \(iA\). Since \(A^2-2u=B\), the approximation is \(1-AS_1+(A^2 S_1^2-BS_2)/2\) with error at most \(5A^3 S_1^3\). Above the first zero factor \(AS_1\ge1\) and \(B\le A^2\), which gives the same bound directly. Now apply the [factorial-moment Newton expansion](https://github.com/eliottcassidy2000/math/blob/1de75d5fac6af11f1a9180b1f7d1da8afa8d9057/research/weil-selector-second-order-hypergeometric-poisson-transfer.md): \(|\Delta^j f(0)|\le2^j\), \(S_1^2=(j)_4/4+(j)_3+(j)_2/2\), and \(S_2=(j)_3/3+(j)_2/2\). This gives the formula and absolute remainder.

**Vanishing-curvature test.** If every core pair fails, then \(F(\lambda)=(1+\lambda)e^{-\lambda}\). At \(\lambda=1\) its first finite correction is zero, but its next one is positive:
\[
P-\frac2e=\frac1e\left(\frac{A^2}{4}-\frac B6\right)+O(A^3).
\]
In particular for \(N=K^2\), \(r=K\), this is \(2/(3eN)+O(N^{-3/2})\). At \(K=1024\) the exact finite excess is \(2.34120\cdot10^{-7}\); the formula predicts \(2.33549\cdot10^{-7}\).

**Matching premium is a different source of the same-scale error.** With \(r=K=\sqrt N\), the pure balanced two-clique compatibility core falls below its ideal iid Poisson forecast by \((3e^{-1/2}/4-e^{-1})/K+O(K^{-2})\). Add a cross perfect matching. Its exact mixed-pair premium is \((K/2)\binom{N-K}{r-2}/\binom Nr\); it creates no mixed triples. This supplies \(e^{-1}/(2K)+O(K^{-2})\), enough to reverse the sign: the repaired core lies above the pure ideal forecast by \((3e^{-1}/2-3e^{-1/2}/4)/K+O(K^{-2})\). These are effects on the stated omission model, not on prime adjacency.
