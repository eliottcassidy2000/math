# Quantitative two-scale Local Hopf repair and approximate reflection

2026-11-28. **Quantitative consequence of the stated Local Hopf certificate, not an independent certificate of its curvature identities.** Taking the curvature and jet inequalities in the [linked proof](https://raw.githubusercontent.com/vixhal-baraiya/local-hopf-problem/main/proof/PROOF.md) as inputs, a fixed power law suffices: for some absolute \(a,b,t_1>0\), its metric has
\[
\min_{\pi}\sec_{G_{t,s}}(\pi)\ge b s^3
\quad(0<t<t_1,\quad 0<s<a t^{27}).
\]
This replaces the unspecified admissible \(s_0(t)\) by a uniform power bound, though the constants are not evaluated. It gives a specific smooth path \(2G_{t,\exp(-1/t)}\) to the round product, rather than an unspecified diagonal sequence. Separately, a torus reflection preserved to order \(s^k\) forces the smallest tangent-plane curvature to be at most \(O(s^{2k})\); merely changing an invariant coefficient cannot give the source's cubic margin.

This continues the [November two-scale note](../local_hopf_roundable_wilson_20261126), the [August componentwise repair quotient](../../../01-canon/theorems/THM-3990-componentwise-harmonic-obstruction-and-repair-quotient.md), and the warning about completed strata in the [older Hopf/S6 work](../../../07-reflections/hopf-s6-triangle-family-conductor-clutch-and-crossfrontier-root-20260824.md). No result here decides the distinct \(S^6\) complex-structure problem.

## 1. Keep a positive quadratic coefficient before estimating the tilt

Let \(\lambda=c_0t^3\le1\), for small fixed \(c_0>0\). The linked proof's Lemma 4.1 and Proposition 4.2 give \(F_0\ge\lambda\,d(\pi,Z)^2\) for a fixed numerator/sectional normalization. Indeed that lemma has distance constant \(O(1+t^{-3/2})\); the plane map and its inverse have bounded derivatives since the Cheeger endomorphism extends invertibly to \(t=0\). Fixed tubular coordinates on the completed compact \(Z\) give a comparable normal inequality. No regular-pair coordinate limit is used to invert a Hessian. The source's first and second tensors and \(g_t\) have uniform all-order bounds, including \(t\)-derivatives: their rational denominators stay bounded away from zero on the box and the fixed Chebyshev series converge with all derivatives. The positive lower bound on the metric is also uniform.

In a normal fiber at \(x\in Z\), write \(F_0,F_1,F_2,F_3^{\rm bare}\) for the Taylor coefficients of the numerator prior to the final conformal term (so the bare third coefficient includes the nonlinear effects of the earlier tensors). Let \(H\) be the normal Hessian of \(F_0\), \(g=\nabla_\perp F_1\), and \(a_x=-H^{-1}g\). The source gives the reduced second-order coefficient
\[
U_2=F_2(x,0)-\tfrac12 g^\top H^{-1}g\ge0
\]
on the completed \(Z\). Consequently \(g^\top H^{-1}g=O(1)\). Since \(H\ge 2\lambda I\), this gives \(|a_x|=O(\lambda^{-1/2})\), not just \(O(\lambda^{-1})\). Differentiating \(H a_x=-g\) in \(x\) then gives
\[
\|a_x\|_{C^j}=O_j(\lambda^{-j-1/2})
\]
by induction. The bare third reduced coefficient is a polynomial of degree at most three in \(a_x\) with bounded smooth coefficients, by the normal minimum expansion in §3 of the source. Therefore \(\|U_3^{\rm bare}\|_{C^j}=O_j(\lambda^{-j-3/2})\). Here \(C^j\) measures the \(x\)-derivatives; for mixed \(t,x\) derivatives the same polynomial-loss argument works, since the unperturbed \(H,g\) have bounded derivatives in \(t\) as well.

## 2. Budget the Poisson repair in the norm it actually needs

The source's equatorial torus \(\Sigma\) is fixed; its flat Laplacian is uniformly elliptic in the fixed torus coordinates \((U,V)\). In the normalization used there the right side of the mean-zero Poisson equation is \(U_3^{\rm bare}|_\Sigma/h-\mu_t\), where \(h=1+2t\) and \(\mu_t=(40000h^2)^{-1}\). On every nonzero Fourier mode the inverse multiplier is \(O(|n|^{-2})\), uniformly in \(t\). For each integer \(j\ge0\), Cauchy–Schwarz with \(\sum_{n\ne0}|n|^{-4}<\infty\) gives
\[
\|\chi_t\|_{C^j}\le C_j\|U_3^{\rm bare}|_\Sigma/h-\mu_t\|_{H^j}
=O_j(\lambda^{-j-3/2}).
\]
A fixed tubular extension and cutoff preserve these estimates. Thus the conformal repair tensor \(h^{(3)}\) has \(C^2=O(\lambda^{-7/2})\) and \(C^3=O(\lambda^{-9/2})\). Its mixed parameter derivatives also have polynomial bounds, by differentiating the Fourier multiplier and the right side. The corrected \(U_3\) on \(\Sigma\) is bounded below by a fixed \(b_0>0\) by the source's cubic certificate. This is why solving the Poisson equation is more than smoothing a marginal: it preserves the constant mode on the completed torus, but costs powers of the normal spectral gap in spatial norms.

## 3. Put both minimizations on the same parameter budget

Here and below all estimates have constants independent of small \(t\). Work initially in the range \(s\le a\lambda^9\), with \(a\) to be shrunk. Expand the curvature numerator in \(s\) and an independent parameter multiplying the repaired tensor normalized to have bounded \(C^2\)-norm, then substitute the latter parameter as \(s^3\lambda^{-7/2}\). Its linear term supplies the added \(F_3\). Smooth dependence on a metric and its two jets gives
\[
F=F_0+sF_1+s^2F_2+s^3F_3+O(s^4\lambda^{-7/2})
\]
uniformly: the error is bounded by \(C(s^4+s^4\lambda^{-7/2}+s^6\lambda^{-7})\). The expansion is inside a fixed positive-metric set. The full \(F_3\) is \(O(\lambda^{-7/2})\) in \(C^0\) and \(O(\lambda^{-9/2})\) in \(C^1\).

Off a fixed tube, \(F\ge c\lambda-O(s)\) is positive with more than the desired margin. In a normal fiber a minimizer has \(|w|\le C s/\lambda\): compare with \(w=0\), use \(F_1(x,w)=O(|w|)\), and bound \(s^3F_3\) and the remainder by \(O(s^2)\). Write \(w=sz\). On this ball the rescaled expansion is
\[
F=s^2P_2(z)+s^3P_3(z)+O(s^4\lambda^{-11/2}).
\]
The remainder uses \(D_w^4F_0,D_w^3F_1,D_w^2F_2=O(1)\), \(\|D_wF_3\|=O(\lambda^{-9/2})\), and \(|z|\le C/\lambda\). The cubic \(P_3(z)-F_3(x,0)\) has uniformly bounded polynomial coefficients, so its Lipschitz constant on this ball is \(O(\lambda^{-2})\). Comparing to \(z=a_x\) and completing the quadratic therefore costs \(O(s^4\lambda^{-5})\). This proves the uniform lower estimate
\[
\min_w F\ge s^2U_2+s^3U_3-C s^4\lambda^{-11/2}.
\]

On \(Z\), \(\rho=1-\langle n,e_z\rangle^2\) is comparable to \(r^2\), where \(r=d_Z(x,\Sigma)\). Near \(\Sigma\) this follows in the smooth torus-bundle coordinates over \(\mathbb{RP}^2\) from the quadratic vanishing of \(\rho\) in the base; away from the torus it follows by compactness on the completed stratum. By the source's bound \(U_2\ge\kappa_2'\rho\), and by the Lipschitz bound on \(U_3\) and its positive value on \(\Sigma\),
\[
\min_w F\ge c_1s^2r^2+s^3(b_0-C\lambda^{-9/2}r)-Cs^4\lambda^{-11/2}
\ge b_0s^3-C' s^4\lambda^{-9}.
\]
The square completion here is on the **second** stratum, not a second use of the first Hessian. Shrinking \(a\) gives the claimed \(b s^3\) bound after uniform area normalization. Since \(\lambda=c_0 t^3\), the exponent is \(27\). This is a sufficient power, not an optimal threshold for the actual tensors.

With \(s=\exp(-1/t)\), every fixed spatial or parameter derivative of the perturbation tends to zero since the corresponding tensor norms grow at most polynomially in \(1/t\). Extend at \(t=0\) by the round product after the factor of 2. This proves smooth convergence along the specified path; the correction to the Cheeger path is flat in \(t\) at zero. The power choice \(s=t^N\) with \(N>27\) already gives positivity for small \(t\), but the estimates here alone do not justify smooth convergence of this power choice in every derivative; for example they do justify \(C^{25}\) convergence for \(s=(a/2)t^{27}\).

## 4. Approximate symmetry has a measurable cost

Let an involution \(R\) have the torus \(\Sigma\) as a fixed component, and suppose \(\|R^*g-g\|_{C^1}=O(s^k)\), uniformly over a bounded positive-metric family. The averaged metric \((g+R^*g)/2\) makes the same torus totally geodesic. The connection and orthogonal projection in the second fundamental form depend locally Lipschitz-continuously on the metric and its first derivatives, so \(\|II_g\|=O(s^k)\). The Gauss equation and Gauss–Bonnet give
\[
2\int_\Sigma\sec_g(T\Sigma)=
\int_\Sigma (|II_g|^2-|\operatorname{tr}II_g|^2)=O(s^{2k}).
\]
In particular some tangent plane has sectional curvature at most \(C s^{2k}\). For a cubic uniform lower margin \(b s^3\), one cannot leave the reflection unbroken through order \(s^1\) (which would mean \(k\ge2\)). This does **not** rule out positivity at a higher order. It does give a concrete necessary condition on any alternative first-order tensor that aims for a cubic certificate. The shared idea with the [marked Bott and tournament work](../chanpak_bott_cayley_periods_20261115/BOTT.md) is to name the observer before forgetting symmetry-breaking data: a correction invisible to the normal connection at first order cannot supply the claimed cubic margin. There is no curvature identity for tournament path counts.

The [Mills tree](../chanpak_mills_buenos_aires_periodic_20261128) shows a useful contrast. Here the minimum is controlled over **all** two-planes for **every** small \(t\), so one can select a path through a whole parameter wedge. At the critical Mills exponent the corresponding arithmetic control is only density one. Its bad sets can still intercept the descendants, so the same passage to a uniform choice is not available from that estimate alone.

## Replay

Run python3 replay.py. It checks the two successive exact square completions in rational scalar models, including situations where keeping the positive cubic value alone predicts the wrong sign. The replay is not a geometric certificate of the source tensors.
