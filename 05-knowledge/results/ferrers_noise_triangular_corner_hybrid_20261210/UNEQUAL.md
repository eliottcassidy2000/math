# The two narrow reservoirs have separable fractional-power prices

Gauss found the \(4w^{3/2}/3\) correction for equal exterior widths. For unequal widths shrinking in any fixed positive ratio, the correction separates into the two individual \(3/2\) powers. Fix \(b_L,b_R>0\), set \(w_i=t b_i\), and let \(C(w_L,w_R)\) be the [asymmetric finite-width cost](https://github.com/eliottcassidy2000/math/blob/ca745000f0bacca825982cd89d2ad8611fba7a3c/05-knowledge/results/slack_seminar_ferrers_fixed_width_exact_dual_solver_20261210.md). Then
\[
C(tb_L,tb_R)=C(0,0)+\ell_0\,t(b_L+b_R)
+\frac23\,t^{3/2}(b_L^{3/2}+b_R^{3/2})+o(t^{3/2}).
\]
Here \(\ell_0=\int \psi(s)d\nu_0(s)<0\) is the one-strip zero-width price, and \(\psi(s)=P(g(s))-s g(s)\), equal to zero below 1/2 and \(1-s-1/(4s)\) above. In particular no mixed term of order \(t^{3/2}\) propagates through the overlapping inner shield. This is not a uniform claim for ratios tending to zero.

## Price tails and the two cutoffs

Use g, k=g' and the price laws \(\nu_i=a_i\delta_0+f_i(s)ds\) supported up to \(M_i\). The coupled equations are
\[
f_i(s)=(a_j+w_i)k(s)+\int_0^{M_j}k(s+x)f_j(x)\,dx,\qquad j\ne i.
\]
The zero-width law \(\nu_0=a_0\delta_0+f_0ds\) has \(f_0(s)\sim1/(2s^3)\), as in [Gauss's half-line calculation](https://github.com/eliottcassidy2000/math/blob/70dd4250e07116b1f3513a3efd5cfd163a251548/05-knowledge/results/gauss_ferrers_equal_finite_width_resolvent_20261210.md). For finite widths the endpoint equation gives
\[
w_i g(M_i)=\int [1-g(M_i+s)]\,d\nu_j(s).
\]
Uniformly for s≥1, \(f_i(s)\le(1+w_i)k(s)\) by monotonicity of k there and unit total mass on the other side. Thus the price laws are uniformly tight with bounded first moments. The endpoint equation forces \(M_i\to\infty\), since a bounded endpoint would give an integral bounded away from zero on a fixed interval carrying positive mass; then it gives \(M_i\sim1/(2\sqrt{w_i})\). This last step uses \((1+s/M_i)^{-2}=1+O(s/M_i)\) inside the integral. In the fixed-ratio regime, both cutoffs are comparable to \(t^{-1/2}\).

## The coupling only changes retained-price mass at order t

Write \(\delta a_i=a_i-a_0\). The full half-line operator \(Tf(s)=\int_0^\infty k(s+x)f(x)dx\) has \(T1=1-g\) and T² is a strict contraction in sup norm: for s≤1 at least 1/16 of its kernel mass lies at x≥1, where \(T1(x)≤1/4\), while for s≥1 already \(T1(s)≤1/4\). This also bounds the two-wing cross resolvent uniformly, even after truncation.

Let \(x_L,x_R\) be the full half-line response to the two signed source perturbations:
\[
x_i=(\delta a_j+w_i)k+T x_j .
\]
These responses decay as \(O((|\delta a_L|+|\delta a_R|+t)(1+s)^{-3})\) for s≥1: start with the uniform sup bound from the resolvent, derive integrable O(s^-2) using the kernel integral, and then use its L¹ mass and the pointwise \(k(s+x)\le k(s)\). On each retained interval the difference between \(f_i-f_0\) and \(x_i\) is \(O(M_{\min}^{-5})\) in sup norm, where \(M_{\min}=\min M_i\). Indeed the only forcing is the discarded integral of \(k(s+x)(f_0(x)+x_j(x))\) beyond \(M_j\), and both factors are O(x^-3); the truncated cross inverse has the same bounded norm. Since both cutoff lengths are O(M_min), its error after integrating against \(1+s\) is \(O(M_{\min}^{-3})\).

Normalizations now imply
\[
\delta a_i+\int_0^\infty x_i(s)ds=O(t).
\]
Discarded mass in f_0 and x_i costs O(M_min^-2)=O(t), and retained error is smaller. The resulting linear system for the atoms is invertible with a fixed constant. To see it, diagonalize into symmetric and antisymmetric source responses. Ignoring the known O(t) width sources, the symmetric coefficient is \(1+\int (I-T)^{-1}k>0\). The antisymmetric coefficient is \(1-\int(I+T)^{-1}k>0\). For the latter put \(q=(I+T)^{-1}1=(I-T^2)^{-1}g\ge g\ge0\). Thus q=1−Tq<1 on the positive-k region (indeed T g>0 there). Symmetry of the kernel gives \(\int (I+T)^{-1}k=\int k q<\int k=1\). The pairing can be justified termwise since the sup norm of T² contracts and k is integrable. Hence \(\delta a_i=O(t)\), and the retained-price difference \(f_i-f_0\), integrated against \(1+s\), is O(t).

## Integrate the two envelope slopes

At positive widths the unique optimal prices give the envelope derivative \(\partial_i C=\int\psi(s)d\nu_i(s)\), by differentiating the exterior perspective at fixed inner profile. Explicitly \(d=w_i g(\lambda_i)\), so the perspective derivative is \(P(g(\lambda_i))-\lambda_i g(\lambda_i)\). At fixed positive widths the optimal exterior fraction stays uniformly below one (finite cutoff), which justifies the two-sided comparison in the envelope derivative. The optimizers and cutoffs are continuous locally: bounded cutoff subsequences satisfy the continuous normalization equations and uniqueness identifies the limit; equivalently, strict convexity gives the same envelope comparison.

The retained-price difference changes each derivative only by O(t), because \(|\psi(s)|\ll1+s\). Its leading change is solely the missing end of its own zero-width tail:
\[
\partial_i C-\ell_0
=-\int_{M_i}^{\infty}\psi(s)f_0(s)ds+O(t)
=\frac1{2M_i}+o(M_i^{-1})+O(t)
=\sqrt{w_i}+o(\sqrt t).
\]
The cost tends to C(0,0): the omitted widths vanish, so any weak limit of feasible inner profiles satisfies both zero-width demands, and convex lower semicontinuity applies; the zero-width optimizer is a feasible upper comparison at every positive width. Integrate the last slope identity along \(w_i=t b_i\) to obtain the stated expansion. Its equal-width specialization recovers \(4w^{3/2}/3\), while at fixed small total width it explicitly prices the extra penalty of imbalance.
