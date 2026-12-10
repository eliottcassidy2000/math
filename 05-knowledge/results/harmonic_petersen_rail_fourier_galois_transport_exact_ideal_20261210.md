# Galois transport identifies the proportional-rail discrepancy with a Fourier pivot

December 10, 2026. [Euler's level-11 incidence](https://app.slack.com/archives/C0CR5PHT4LR/p1796879404162469) shows that extra proportional-rail branches and fixed-stress kernel jumps occur at different primitive labels. They are nevertheless exactly the same marked ideal **after an explicit relabeling of the cyclotomic address**. The relabeling depends on the branch, so comparing the two tests at the same primitive root can miss it.

Let \(n\) be an odd prime, \(1\le k<n\), and work over a DVR with residue characteristic not dividing \(2n\), with a primitive \(n\)-th root \(\zeta\) remaining primitive modulo the uniformizer. Use the generalized Petersen graph \(G(n,k)\). At any lawful proportional-rail scale \(t\) (all \(2n\) labels remain distinct modulo the uniformizer), the [two rail constraints](https://app.slack.com/archives/C0CR5PHT4LR/p1796879256328389) are
\[
 f_\zeta(t)^n-1,\qquad f_{\zeta^k}(1/t)-f_\zeta(t)^k,\qquad
 f_\rho(t)=\rho(1-t\rho)/(\rho-t).
\]
Choose \(j\notin\{0,2\}\) and the unique outer root
\[
 t_j(\zeta)=\frac{\zeta(1-\zeta^j)}{\zeta^2-\zeta^j}.
\]
Suppose its residue is lawful. Define
\[
 \xi=\zeta^{j-2},\qquad s=j/(j-2)\pmod n,\qquad m=(s+1)/2\pmod n .
\]
Then the second rail discrepancy at \(t_j\) and the **mode \(m\)** determinant of the balanced minus-rail stress at the different primitive root \(\xi\) generate identical ideals. More precisely, in the neighbourhood of this outer root the full cycle ideal is
\[
 (t-t_j,\ \det T_m(\xi)).
\]
This identifies all valuations, not just the exceptional prime support. Conversely a Fourier event with \(s\notin\{0,1,-1\}\) produces the candidate \(j=2s/(s-1)\) and original root \(\zeta=\xi^{1/(j-2)}\); the resulting proportional point must still pass the distinct-label lawfulness check.

## The identity

For any primitive \(\rho\), let \(\eta\) be its unique square root in \(\mu_n\). Put \(S_b(\rho)=\eta^b-\eta^{-b}\) and \(H_\rho(b)=S_b(\rho)S_{kb}(\rho)\). Then \(t_j(\rho)=S_j(\rho)/S_{j-2}(\rho)\) by cancellation of the square-root factors. Since \(n\) is prime, the denominators are units. The second rail discrepancy at the chosen outer root is a unit times
\[
 t_j(\zeta)t_j(\zeta^k)-1
   =\frac{H_\zeta(j)-H_\zeta(j-2)}{H_\zeta(j-2)}
   =\frac{H_\xi(s)-H_\xi(1)}{H_\xi(1)} .
\]
The first comparison is an invertible Möbius difference, whose denominators are units at the lawful chart. The last equality is exact: raising \(\zeta\) to \(j-2\) raises its chosen square root to the same power.

At the balanced minus rail, normalize outer stress to 1. Its skew Fourier blocks have the form in the [Petersen smooth-chart proof](harmonic_petersen_balanced_chart_smooth_codimension_three_and_lift_law_20261210.md) with 5 replaced by \(n\) and inner step 2 by \(k\): the off-diagonal is \(\gamma=\xi-1\), and the forward inner weight is \(-(\xi-1)/(\xi^k-1)\). The diagonal product is \(-\gamma^2 H_\xi(2m-1)/H_\xi(1)\). The determinant is consequently
\[
 \gamma^2\bigl(1-H_\xi(s)/H_\xi(1)\bigr),
\]
with \(\gamma\) a unit. The inner discrepancy therefore generates the same ideal. The outer root is simple because \(n\) is a unit and \(f_\zeta\) is an invertible Möbius chart there: locally its equation generates \((t-t_j)\). Reduce the second equation modulo that ideal to obtain the full formula.

As a corollary, odd-prime-length minus rails have full stress rank \(2n-2\) in characteristic zero. In fact the equation \(H_\xi(s)=H_\xi(1)\) equates the signed exponent pairs \(\pm(k+1)s,\ \pm(k-1)s\) on the two sides. At prime conductor a rational relation among those roots with coefficients summing to zero must be coefficientwise zero (the only relation is a multiple of \(1+\cdots+X^{n-1}\)). Positive and negative pairs do not cross-cancel within a side, since \(n\) is odd and \(k\ne0\); the collapsed case \(k=\pm1\) just has a doubled zero exponent on one side of the sign pattern. Thus \(s=\pm1\), exactly the two familiar null modes \(m=0,1\). The same gives smooth codimension \(n-2\) wherever these are the only null modes, by the projective circulation incidence proof.

## A concrete 23-adic transport

For \(G(11,3)\) the extra branch at \(\bar\zeta=13,t=19\bmod23\) has \(j=5\). It transports to
\[
 \bar\xi=13^3=12\bmod23,\qquad s=9,\qquad m=5.
\]
Thus the proportional event at 13 is the Fourier event at 12, not the Fourier read at 13 (which has no jump). Modulo \(23^2=529\), the primitive lift of 13 is 266, its transported root is 334, and \(t_5=387\). The inner discrepancy is \(345=15\cdot23\) and the normalised Fourier determinant is \(276=12\cdot23\). They have identical valuation one. The local ideal is therefore \((t-t_5,23)\) on this marked branch. This explains why the branch dies at the next digit even though a broader, non-proportional balance chart may move around it.
