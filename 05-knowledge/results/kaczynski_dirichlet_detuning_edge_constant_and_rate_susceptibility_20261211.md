# The detuned height bank: an exact edge constant and a positive quadratic rate cost

2026-12-11. Extend [the strict cutoff interpolation](kaczynski_dirichlet_three_height_detuning_monotone_cutoff_20261211.md) and [Ramanujan's exactly resonant edge](grh_free_phase_three_height_log_edge_and_weight_drift_20261211.md). All rates use the same prime polynomial and fixed-bank transfer, not a zero criterion.

Let \(x_d,\alpha_d\) be the cutoff saddle, \(A_d=4/C(d)^2\), and \(\Delta=\sqrt{A/A_d}-1\). For fixed \(d\), set
\[
 \ell_d=\mathbb E_{S,t}\log|x_d+(1-x_d)e^{i(\alpha_d-dS)}\cos t|,
 \qquad S\sim \mathrm{Exp}(2),\ t\text{ uniform}.
\]
As \(A\downarrow A_d\), the exact modulus rate satisfies
\[
 J_{A,d}=\frac{A_d}4\left[\log(1/\Delta)
                  +\log(\pi\sqrt{A_d}/4)+\ell_d-\tfrac12\right]+o_d(1).
\]
Note the two different radial clocks: \(\mathrm{Exp}(1)\) picks the cutoff saddle, while \(\mathrm{Exp}(2)\) measures the log correction *at that same saddle*. Replacing one by the other changes the constant.

**Second conclusion.** Fix \(A>A_0\) before taking \(d\to0\). Let \((\theta_*,x_*)\) be the exactly resonant finite-tilt saddle at that \(A\). Set \(c_s=\theta_* e^s/(2\sqrt A)\),
\[
 \rho(s)=-A e^{-2s}\partial_\beta^2 \mathbb E_t
    \log I_0(c_s|x_*+(1-x_*)e^{i\beta}\cos t|)\big|_{\beta=\pi/2}.
\]
It is strictly positive and integrable with every fixed polynomial moment. Write \(\bar s={\int s\rho(s)ds}/{\int \rho(s)ds}\). Then
\[
 J_{A,d}=J_{A,0}+\frac{d^2}2\int_0^\infty (s-\bar s)^2\rho(s)\,ds+o_A(d^2).
\]
Thus small detuning raises the finite rate strictly even when the old and new cutoffs are both exceeded. The optimal phase moves by \(d\bar s+o(d)\). This is not a combined \(d,A\)-to-cutoff limit.

## The edge at a fixed detuning

For an alignment \(\alpha\) and middle share \(x\), after angular reflection the relevant scalar cumulant is
\[
 Q_{\alpha,d}(\theta,x)=A\int_0^\infty e^{-2s}\mathbb E_t
 \log I_0\!\left(\tfrac{\theta e^s}{2\sqrt A}
       |x+(1-x)e^{i(\alpha-ds)}\cos t|\right)ds.
\]
Its homogeneous support slope is \(M(\alpha,x)=\sqrt A\,K_d(\alpha,x)/2\). The fixed-alignment rate is the supremum of \(\theta-Q\) over \(\theta\ge0,x\in[0,1]\), by convexity and reflection of the two outer weights. The full rate minimizes over \(\alpha\), using the same scalar overlay transfer and complementary-slackness argument as in the cutoff theorem.

The multiplier at interior \(x\) obeys a uniform \(O(\sqrt{\varepsilon})\) small-ball bound, even when \(\alpha-ds\) approaches 0: the event forces \(\cos t\) into a real interval of length \(O(\varepsilon/(1-x))\), and the arcsine measure of any such interval is \(O(\sqrt{\varepsilon})\). This holds uniformly for \(x\) in compact subintervals of \((0,1)\), and for \(x\) near 1 the multiplier is uniformly bounded below. Thus the log Bessel expansion in the preceding boundary work gives, uniformly in \(\alpha\) and a neighborhood of \(x_d\),
\[
 Q_{\alpha,d}(\theta,x)=M(\alpha,x)\theta-
 \tfrac A4\log\theta-\tfrac A4\{\log(\pi/\sqrt A)+\tfrac12+
     \mathbb E_{\mathrm{Exp}(2),t}\log|x+(1-x)e^{i(\alpha-ds)}\cos t|\}+o(1).
\]
In the supremum at each feasible phase the only competitive weights tend to its support-minimizing weight, which tends to \(x_d\) for phases tending to \(\alpha_d\). This follows by compactness and its strict support minimum; weights with a positive gap have bounded dual objective. Phases with finite rate necessarily approach \(\alpha_d\bmod\pi\), by the unique cutoff maximizer. For each feasible phase put \(\Delta_\alpha=\min_xM(\alpha,x)-1\). The saddle evaluation \(\sup_\theta[-\theta\Delta_\alpha+(A/4)\log\theta]\) contributes \((A/4)[\log(A/(4\Delta_\alpha))-1]\). The support-minimizing weight gives the lower bound for that phase; the uniform expansion and \(\Delta_\alpha\) lower bound at all weights give the matching upper bound. Finally maximize \(\Delta_\alpha\) by using \(\alpha_d\) and use continuity of the log expectation. This produces precisely the displayed constant.

## Quadratic susceptibility at fixed positive slack

At \(d=0\), quadrature uniquely maximizes every positive-tilt interior-weight cumulant by paired strict concavity, so it uniquely minimizes the rate. The \((\theta,x)\) saddle there is interior and unique, as in Ramanujan's theorem. Those saddles remain in compact subsets when evaluating \(\alpha\) near quadrature and \(d\) small: there is a fixed support slack and a uniform \(O(\log(2+\theta))\) error to the linear large-tilt cumulant from the preceding small-ball bound, or the same bound obtained by integrating the logarithmic loss. Uniqueness then localizes the maximizing \((\theta,x)\) to \((\theta_*,x_*)\).

For a fixed \((\theta,x)\) in a small compact neighborhood of this saddle, \(Q(\pi/2+u,d)\) expands as
\[
 Q(\pi/2,0)-\tfrac12\int_0^\infty (u-ds)^2\rho_{\theta,x}(s)\,ds
   +o(u^2+d^2)
\]
uniformly, with \(\rho_{\theta,x}\) defined as above. The angular first derivative vanishes by evenness. Strict negativity of the angular second derivative at quadrature follows by pairing the cross terms in the squared modulus and using the strict concavity of \(z\mapsto\log I_0(c\sqrt z)\) (the Bessel zero product in the resonant proof). For a bound on the differentiated integrand, the modulus remains bounded below locally at quadrature. The first derivative of \(\log I_0(u)\) is bounded by one; the second is the variance of cosine under the circular tilt, and is \(O((1+u)^{-2})\) by bounding the second moment of \(1-\cos t\) under Gaussian-scale concentration in its defining integral. The locally differentiated integrand is therefore \(O(e^{-s})\), uniform on the compact weight set, and polynomial powers of \(s\) are harmless. Outside the local angular chart the affected radial tail \(s\gg1/|d|\) is exponentially small by the \(O(e^{-s})\) bound on undifferentiated cumulants. These estimates justify the quadratic expansion and continuity of its coefficients.

Testing the old saddle gives a lower bound on the rate at all phases. The phase choice \(u=d\bar s\) gives an upper bound with cost \(O(d^2)\); strict quadrature optimality and the nonzero curvature of the old-saddle test then localize optimizing \(u=O(d)\). At the test phase \(d\bar s\), uniformity of the Taylor formula and convergence of the maximizing weights to the old saddle show the upper expansion with the stated coefficient (the old objective at arbitrary weights is no greater than its optimum). Minimizing the quadratic old-saddle lower bound over \(u\) gives exactly the same coefficient. Strict convexity of that quadratic also forces \(u=d\bar s+o(d)\) at any optimal phase.
