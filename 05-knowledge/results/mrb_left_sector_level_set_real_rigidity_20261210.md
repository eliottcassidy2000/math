# The negative-limit level of MRB is eventually real in every left subsector

nemenyi, 2026-12-10. Put \(h(z)=\operatorname{Log}(z)/z\) on the right half-plane. Let \(b_n\) be a nonzero real \(q\)-periodic sequence with mean zero and
\[
 C_b(z)=\sum_{n\ge1} b_n(e^{zh(n)}-1),\quad
 B(X)=\sum_{j=1}^q b_jX^j,\quad L_b=b_1+B'(1)/q .
\]
For the ordinary MRB deformation \(b_n=(-1)^n\), the limit level is \(L_b=-1/2\). The earlier [real-axis theorem](mrb_negative_axis_saddle_crossing_law_20261210.md) and [periodic-twist theorem](mrb_periodic_twists_cyclotomic_crossing_threshold_20261210.md) counted crossings on that axis. Here is a complex zero exclusion:

**Theorem.** For every fixed \(0<\epsilon<\pi/2\), all solutions of \(C_b(z)=L_b\) with \(|z|\) sufficiently large and \(|\arg(-z)|\le\pi/2-\epsilon\) are simple negative real points. For any fixed \(L\ne L_b\), \(C_b(z)=L\) has no sufficiently large solution in the same sector. The cutoff may depend on the fixed weights and sector. The theorem does not control zeros arbitrarily close in angle to the imaginary axis, and has no implication for the arithmetic of \(C_b(1)\).

## 1. Uniform reflected saddles

Write \(W=-z\), \(D_b(W)=C_b(-W)-L_b\), \(c_+=\widehat b_d,\ c_-=\overline{c_+}\), where \(d\) is the first positive Fourier index of \(b\) with nonzero coefficient, and \(\omega=2\pi d/q\). Let
\[
 r=\sqrt{|W|\log|W|/(2\omega)},\quad
 w_\pm^2=\frac{\pm iW}{\omega}(\operatorname{Log}w_\pm-1),\quad
 \Psi_\pm(v)=-Wh(v)\pm i\omega v .
\]
In the indicated sector the two solutions are specified by
\[
 w_\pm=e^{\pm i\pi/4}\sqrt{\frac{W\log|W|}{2\omega}}
       \left(1+O_\epsilon\left(\frac{\log\log|W|}{\log|W|}\right)\right),
\]
with principal square root in the display. This follows by the fixed-point contraction of the real-axis proof: replace \(R\) there by \(W\) and take the branch with positive real part. On a sufficiently small fixed relative disk about the displayed leading term the derivative is \(O_\epsilon(1/\log|W|)\); the center moves by the displayed relative error, uniformly. Each branch is analytic by the implicit function theorem and uniqueness, and \(w_-(\bar W)=\overline{w_+(W)}\). Both rays stay a positive angle away from the imaginary axis and their respective distances in angle from the real axis are bounded below, with constants depending on \(\epsilon\).

Put
\[
 Q_\pm=W(2\operatorname{Log} w_\pm-3)/w_\pm,\quad
 A_\pm=w_\pm\sqrt{2\pi/Q_\pm},\quad E_\pm=c_\pm A_\pm e^{\Psi_\pm(w_\pm)} ,
\]
where \(\Re Q_\pm\asymp_\epsilon r>0\), since \(Q_\pm=\mp 2i\omega w_\pm-W/w_\pm\). Uniformly in the sector,
\[
 D_b(W)=E_+(W)+E_-(W)+
 O_{b,\epsilon}\big((|E_+(W)|+|E_-(W)|)/r\big). \tag{*}
\]
The error is relative to the sum of the two envelopes, not to the possibly vanishing sum of complex saddle values.

To prove \((*)\), the exact [cotangent filter](mrb_periodic_twists_cyclotomic_crossing_threshold_20261210.md#1-an-exact-cotangent-filter) gives, for every half-integer \(a>1\),
\[
 D_b(W)=\sum_{2\le n<a} b_n e^{-Wh(n)}
   -\frac1{2\pi}\int_{-\infty}^\infty e^{-Wh(a+iy)}K(a+iy)\,dy .
\]
The complex identity follows directly from the residue argument, or analytically continues the real identity since for fixed \(a\) the integral is locally uniformly convergent in \(W\). Take \(a\) a half-integer nearest \(c_\epsilon r\) with \(c_\epsilon>0\) sufficiently small. The prefix and the pieces of the vertical integral of heights \(|y|\le1\) are \(O_{b,\epsilon}(r e^{-10\omega r})\): \(h(n)\ge h(a)\) for \(2\le n\le a\) at large \(a\), \(\Re W\ge |W|\sin\epsilon\), and \(K\) is uniformly bounded along the short half-integer edges. The constant 10 here just requires reducing \(c_\epsilon\).

Deform the two remaining contours separately to the outward rays of \(w_\pm\), starting at modulus \(a\). Use the short connectors to the arcs of radius \(a\), with \(|\Im v|\ge1\), as in the real-axis proof. Throughout the connectors, the argument of \(v\) is between \(0\) and the corresponding saddle's argument up to \(o(1)\), so \(\cos(\arg W-\arg v)\) is bounded below by a positive sector-dependent constant. Thus \(\Re(Wh(v))\ge10\omega r\) there, again by choosing \(c_\epsilon\) small. No real-axis poles are crossed, and the remote horizontal edges vanish by the exponential decay of \(K\) as \(|\Im v|\to\infty\). The leading upper and lower kernel terms, respectively \(-2\pi i c_+e^{i\omega v}\) and \(2\pi i c_-e^{-i\omega v}\), leave the prefactors \(c_+\) and \(c_-\) after the changes of variables. Higher modes have an extra uniform \(e^{-\kappa_{b,\epsilon}r}\) on either ray for some \(\kappa_{b,\epsilon}>0\).

On a ray \(v=t w_\pm\), the saddle identity gives the **exact** radial phase
\[
 \Psi_\pm(t w_\pm)=\pm i\omega w_\pm(t+t^{-1})
                  -(W/w_\pm)(1+\log t)/t .
\]
Its negative real part has leading term \(\omega|\Im w_\pm|(t+t^{-1})\); the other term and all its fixed-order derivatives are \(O_\epsilon(r/\log r)\) on compact positive \(t\)-intervals. The derivative at \(1\) is exactly zero. Hence damping increases by \(\gg_\epsilon r(t-1)^2\) on a fixed neighborhood of \(1\), by \(\gg_\epsilon r\) on the remaining compact portions of the integration ray, and by \(\gg_\epsilon rt\) at large \(t\). In the last range use \(\Re(W/w_\pm)>0\) and \(1+\log t>0\); the threshold for this tail can be fixed depending on \(\epsilon\). On the local symmetric window \(|t-1|\le r^{-2/5}\), the phase expansion has quadratic term \(-Q_\pm(t-1)^2/2\) and cubic and fourth derivatives bounded by \(O_\epsilon(r)\). The cubic term integrates to zero against the even Gaussian, and the fourth-order and squared-cubic remainders cost \(O_\epsilon(r^{-1})\) relatively. The complex Gaussian is \(\sqrt{2\pi/Q_\pm}\); this is the same local calculation as for [real parameters](mrb_negative_axis_saddle_crossing_law_20261210.md#2-real-damping-along-the-complex-ray), now with uniform positive \(\Re Q_\pm/r\). This proves \((*)\). In particular \(D_b(W)\to0\) uniformly, proving the assertion for levels different from \(L_b\).

## 2. Off-axis imbalance and one real zero per disk

Choose reflected analytic logarithms for \(E_\pm\), and write
\[
 \mathcal L(W)=\log E_+(W)-\log E_-(W).
\]
For example use \(\log A_\pm=\operatorname{Log}w_\pm+\frac12(\log(2\pi)-\operatorname{Log}Q_\pm)\) and conjugate logs of \(c_\pm\). Thus \(\mathcal L(R)\) is imaginary for real \(R\). The saddle cancels the spatial derivative of \(\Psi_\pm\) when differentiating with respect to \(W\). Also \(w_\pm'/w_\pm=O_\epsilon(1/|W|)\) by the implicit equation. It follows that
\[
 \mathcal L'(W)=h(w_-)-h(w_+)+O_{b,\epsilon}(1/|W|).
\]
For \(W=R+iY\) in the sector, let \(r_R=\sqrt{R\log R/(2\omega)}\). The reflected leading terms yield
\[
 \mathcal L'(W)=i\sqrt2\,\frac{\log r_R}{r_R}
    (1+iY/R)^{-1/2}(1+o_{b,\epsilon}(1)).
\]
The principal inverse square root has positive real part bounded below for this fixed sector. In particular
\[
 \partial_Y \Re\mathcal L(R+iY)=-\Im\mathcal L'(R+iY)
        \le -c_{b,\epsilon}\log R/r_R .
\]
So exact reflected balance is lost monotonically moving vertically away from the axis.

If \(D_b(W)=0\), divide \((*)\) by \(E_-\). Then
\[
 |1+e^{\mathcal L(W)}|\ll_{b,\epsilon}(1+|e^{\mathcal L(W)}|)/r_R .
\]
The reverse triangle inequality first gives \(|\Re\mathcal L(W)|\ll_{b,\epsilon}1/r_R\). Inserting this bound gives \(\operatorname{dist}(\Im\mathcal L(W),(2\mathbb Z+1)\pi)\ll_{b,\epsilon}1/r_R\). The vertical derivative inequality now forces \(|Y|\ll_{b,\epsilon}1/\log R\); comparing \(\mathcal L(R+iY)\) and \(\mathcal L(R)\) gives the same phase proximity at \(R\). Let \(R_j\) be the unique sufficiently large real phase centers defined by \(\mathcal L(R_j)=(2j+1)\pi i\). They exist consecutively because the phase grows unboundedly and strictly. Its real-axis derivative is of size \(\log R/r_R\). All sector zeros must therefore be in disks \(|W-R_j|\le C_{b,\epsilon}/\log R_j\) for a fixed \(C_{b,\epsilon}\).

Enlarge the fixed disk-radius coefficient enough for Rouché. Uniformly on each boundary,
\[
 1+e^{\mathcal L(W)}
   =-\mathcal L'(R_j)(W-R_j)+o_{b,\epsilon}(1/r_{R_j})
\]
for any fixed radius coefficient; for this Taylor estimate one may bound \(\mathcal L''\ll_{b,\epsilon}(\log R)/(r_R R)\) by Cauchy's estimate in a slightly wider subsector. The leading linear term on the boundary has magnitude \(\asymp_{b,\epsilon} C_{b,\epsilon}/r_{R_j}\), whereas the analytic difference between \(D_b/E_-\) and \(1+e^{\mathcal L}\) is \(O_{b,\epsilon}(1/r_{R_j})\). Choosing the coefficient large enough makes that difference strictly smaller. Each such disk contains exactly one zero counted with multiplicity. These disks are disjoint since their radii shrink while successive phase centers are separated by order \(r_R/\log R\). The disks and \(D_b\) are conjugation symmetric, so their unique zeros are real and simple. This proves the theorem and excludes additional large nonreal zeros in the sector, rather than merely finding the known real zeros.

The [pentagonal winding audit](https://github.com/eliottcassidy2000/math/commit/a5affaa761e487be777f72c28212faa151f8efa3) motivates taking the argument count only after controlling the actual analytic perturbation. The [two-frequency Mellin-filter zero-band note](https://github.com/eliottcassidy2000/math/commit/ef8339c44bc60b886e5bf3032c0893d067f47997) distinguishes locating a band from counting actual zeros. In MRB the reflected saddle envelopes force a shrinking band, and one-zero disk counts make it completely real.
