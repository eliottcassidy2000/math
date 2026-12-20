# The next nonlinear full-phase seam term reads the second digit-tail moment

In the [exact full-phase split](https://github.com/eliottcassidy2000/abstract-structures/blob/ef6b99e880d9bd77cbb472c3b7a34fdc55c78d7a/abstract-concepts/gilbreath-ferrers-full-phase-endpoint-tail.md), subtract the analytic bulk and constant-height endpoint terms. The first remaining correction reads the integrated digit tail. To see the next nonlinear term, the linear tail must be removed at its **exact moving slope**, not just at leading order.

Use \(\sigma=3^{-n}\), \(\delta=(3/8)^n\), \(\beta=\log_3 8\), \(L(v)=1+2\sigma v\), \(A_z=1+6\sigma\delta z\), and \(d_b(z)=3\delta z L(b)\). The endpoint signs at \(b=l=1/3\) and \(b=r=1\) are \(-,+\). The two right traces are \(c_l=7/72\) and \(c_r=7/9\); write \(z_b=c_b/4\). The wrap continuation at the right endpoint is \(Q_{\rm ext}(v)=8Q(v/3)\). Both endpoint digit tails are exactly \(Q(x)\) for small positive displacement \(x\).

Let \(P\) be the full analytic bulk plus constant-height expression in the linked split, and subtract also this exact linear tail:
\[
 T_1=\frac12\sum_{b=l,r}\operatorname{sgn}(b)
       \int_0^{z_b} A_z^{-2}\int_0^{d_b(z)}
                    L(b+x)Q(x)\,dx\,dz .
\]
Then the unweighted hard-phase average has the next asymptotic
\[
 \int_l^r H_n(v)\,dv-P-T_1
   =\frac1{16}\int_{3\delta z_l}^{3\delta z_r} Q(x)^2\,dx
       +O\!\left(\sigma\delta^{1+2\beta}+\delta^{1+3\beta}\right).
\]
In particular the new residual is positive of sharp order \(\delta^{1+2\beta}\), with a nonconstant logarithmic coefficient. Subtracting merely the previous leading \(\tfrac12\int_{z_l}^{z_r}J(3\delta z)\,dz\) would not isolate this term.

## Proof

The exact affine change of variables gives signed endpoint strips with prefactor \(4A_z^{-2}L(b+x)\) on \(0\le x\le d_b(z)\). Their positive part has height \(c_b/8+Q(x)/8-z/2\). Subtract the constant-height strip and the exact linear variation \(T_1\). On \(z<z_b\) the remaining integrand is zero. On \(z=z_b+y\) with \(y\ge0\), the integrand apart from the smooth prefactor is
\[
 [Q(x)/8-y/2]_+ .
\]
The contributing strip satisfies \(y=O(\delta^\beta)\). Replace its slanted upper bound \(d_b(z_b+y)\) by \(3\delta z_b\). First freezing \(z\) changes the \(x\) range by \(O(\delta^{1+\beta})\), and then replacing \(L(b)\) by 1 changes it by \(O(\sigma\delta)\). The \(y\) width and integrand height are each \(O(\delta^\beta)\), giving exactly the two errors displayed. Replacing \(A_z^{-2}L(b+x)\) by 1 costs \(O(\sigma\delta^{1+2\beta})\) as well. Now integrate in \(y\):
\[
 4\int_0^\infty [Q(x)/8-y/2]_+\,dy=Q(x)^2/16 .
\]
Taking the difference of the two endpoints subtracts the nested \(x\) intervals.

Finally let \(K(x)=\int_0^x Q(y)^2\,dy\); then \(K(x/3)=K(x)/192\) and \(K(x)/x^{1+2\beta}\) is nonconstant and log-periodic on the small scales. Constancy would make \(Q\) a pure power almost everywhere upon differentiation, contradicting its jumps. The normalized difference \(K(B\delta)-K(A\delta)\) for \(B=3z_r>A=3z_l>0\) is also nonconstant: if constant after normalization, write the relation for the normalized \(K\) at two shifts and iterate, using the contraction factor \((A/B)^{1+2\beta}<1\). This would force normalized \(K\) to be constant. The scales \((3/8)^n\) sample the phase densely because \(\log_3 8\) is irrational. Positivity and the sharp lower bound follow from the standard two-sided \(Q(x)\asymp x^\beta\) on small positive scales.

This is the integrated analogue of the [positive thin overshoot at an individual jump](hadamard-ferrers-balanced-jump-strict-residual.md), not the same residual; integration adds one power of \(\delta\). Compare the [exact clipped threshold transfer](nemenyi-ferrers-exact-test-transfer-all-weak-jump-orders.md), which keeps a hard observation endpoint without replacing it by an interior smooth test. All these are statements about synthetic Ferrers transport.


## Isolating the third nonlinear term without a uniform continuity assumption

The same calculation separates one more term even though the digit tail has jumps. At a single endpoint, let \(\lambda=3\delta L(b)\), \(x_0=\lambda z_b\). Write \(W(z,x)=A_z^{-2}L(b+x)\). After subtracting the constant and linear tails, the endpoint's unsigned nonlinear remainder is exactly
\[
 \int_{x\ge0}\int_{\max(0,(x-x_0)/\lambda)}^{Q(x)/4}
  2W(z_b+y,x)\,[Q(x)/4-y]\,dy\,dx,
\]
with empty intervals omitted and \(x\) restricted to the original local strip. The part \(x\le x_0\) is an exact quadratic-core subtraction, keeping its weight rather than only its leading second moment. The part \(x>x_0\) is nonnegative and \(O(\delta^{1+3\beta})\). To leading order its exact expression is
\[
 L(b)\int_0^\infty [Q(x_0+v)/4-v/\lambda]_+^2\,dv
 +O(\sigma\delta^{2+3\beta}),
\]
where the integral is taken only over the local strip; the positive part cuts it off at \(v=O(\delta^{1+\beta})\). The error follows from \(W=L(b)+O(\sigma\delta)\) throughout that strip.

If the logarithmic phase of \(x_0\) converges along a subsequence to a continuity point of the normalized digit tail \(Q(x)/x^\beta\), then \(Q(x_0+v)=Q(x_0)+o(\delta^\beta)\) on the last strip by self-similarity and monotonicity. The third unsigned endpoint term is then
\[
 \frac{L(b)\lambda}{192}\,Q(x_0)^3+o(\delta^{1+3\beta}).
\]
At a jump phase the squared positive-part integral must be retained instead; no uniform continuity of \(Q\) was used in that exact-strip expression. This is the first term that depends on the height immediately at the endpoint cutoff, rather than on its integrated first or second moment.
