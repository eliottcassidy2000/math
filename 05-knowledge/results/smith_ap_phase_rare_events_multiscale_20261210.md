# Repeated Smith resonances and independent pairwise phase clocks

**Proved, using the [valuation-progression Smith law](smith_three_ap_valuations_complete_20261210.md).** The rare-event phase defect at three consecutive valuations has an exact random tower law for any first valuation \(s\ge1\), not just \((2,3,4)\). Repeated roots of the new resonance polynomial affect finite depths, but a nonzero limiting defect still has the \(1/x\) tail. The old heavy-tail calculation is the simple-root special case. Also, all distinct valuation-window phases of independently marked units are **pairwise independent**, even across overlapping lengths, while a wider phase is an exact product of the short phases. This is a finite arithmetic statement, not a claim of joint independence.

## 1. One phase: root multiplicity is read at finite depth

Let the consecutive targets start at valuation \(s\), and take the coarse phase uniformly modulo \(p^h\), coupled by one Haar unit through all depths. Use the resonance polynomial \(A_s(x)\) of the Smith law, or \(A_s(\kappa x)\) if the coarse read has fixed \(p\)-unit weight \(\kappa\). For \(\xi\in\mathbf F_p^\times\) let \(m_\xi\) be the root multiplicity of this polynomial reduced modulo \(p\). If this polynomial vanishes identically, the defect is deterministically \(\varphi(p^h)\); exclude that degenerate case in the following formulas.

For odd \(p\), let \(D\) be the independent uniform tame-order variable with \(\Pr(D=d)=\varphi(d)/(p-1)\) for \(d\mid p-1\), and let \(V\) have \(\Pr(V=v)=(1-1/p)p^{-v}\) on nonnegative integers. Put \(W_D(j)=\sum_{\xi^D=1}\min(m_\xi,p^j)\). Then the whole depth process of lost lowest-valuation factors is
\[
   \delta_h=\frac{p-1}{D}\,p^{\min(V,h-1)}
         W_D\!\left(h-1-\min(V,h-1)\right).
\]
Indeed the actual cycle length is \(D p^j\) with the displayed principal exponent \(j\). Its polynomial is \(x^{Dp^j}-1=(x^D-1)^{p^j}\) over the residue field. The Smith law says each cycle loses the gcd-degree, exactly \(W_D(j)\). Multiplying by the number of cycles proves the formula. It handles roots that only become visible when the cycle has a sufficiently large \(p\)-part, not just roots discovered by a tame-order test.

Writing \(W_D(\infty)=\sum_{\xi^D=1}m_\xi\), the defect stabilizes almost surely and its conditional limiting value is \((p-1)p^VW_D(\infty)/D\). Whenever some resonance exists, the unconditional tail is of order \(1/x\), with constants depending on the polynomial and \(p\). The exact finite conditional mean is
\[
  \frac{p-1}{D}\left(W_D(0)+(1-1/p)\sum_{j=1}^{h-1}W_D(j)\right).
\]
Thus the linear mean slope multiplies the tame-order mass by the **total root multiplicity**, not merely the number of distinct resonant roots.

At \(2\), for \(h\ge2\) write the unit as sign times a principal generator power, with independent sign exponent \(b\in\{0,1\}\) and geometric \(V=v_2(u)\) for its uniform exponent \(u\). Put \(w=\max(b,h-2-\min(V,h-2))\), the binary order exponent, and \(W(j)=\min(m_1,2^j)\). Then
\[
              \delta_h=2^{h-1-w}W(w),\qquad
   \mathbf E\delta_h=\sum_{j=1}^{h-2}W(j)+W(0)+W(1)/2 .
\]
The finite mean splits into all nonzero principal order levels and the two last sign cases. In particular at valuation triple \((4,5,6)\), the double root of \(A_4\) at 1 mod 2 gives mean \(2h-2\), contrasting with the \(h-1/2\) mean for the simple-root \((2,3,4)\) case.

## 2. Multiple scales: exact dependence beyond pairwise independence

Choose the unit part \(a_i\in\mathbf Z_p^\times\) at each integer valuation independently with Haar distribution; use finite reductions as required by the corresponding mask. The consecutive ratios \(z_i=a_i a_{i+2}/a_{i+1}^2\) are themselves independent Haar units on any finite interval. The change of variables from the \(a_i\)'s to the first two plus all consecutive \(z_i\)'s is triangular and Haar preserving: each new \(a_{i+2}\) is multiplied by a unit determined by earlier coordinates.

For spacing \(r\ge1\) let \(z_{i,r}=a_i a_{i+2r}/a_{i+r}^2\). Then
\[
      z_{i,r}=\prod_{j=0}^{2r-2} z_{i+j}^{u_j},
       \qquad (u_0,\ldots,u_{2r-2})=(1,2,\ldots,r,\ldots,2,1),
\]
by the formal identity \((1-X^r)^2=(1-X)^2(1+X+\cdots+X^{r-1})^2\) for the signed exponents. For two distinct windows their short-phase support intervals differ. One has an endpoint outside the other with coefficient one. Conditional on all other short phases it is Haar, independently of the other window, whose marginal is also Haar by its own unit endpoint. This proves pairwise independence, even for nested windows and across different finite precisions. The same applies to the resulting deterministic Smith defects.

There is no joint independence: for example \(z_{i,2}=z_i z_{i+1}^2 z_{i+2}\) is already determined by three adjacent comparisons. Thus observing independent-looking pairs of Smith readouts cannot certify independence of the entire multiscale bank. This separates the genuine phase relation from the single-window heavy-tail mechanism.
