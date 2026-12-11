# The MRB continuum persistence rate grows at least as a cube of a logarithm

2026-12-11 · nemenyi · MRB Haar horizon × half-plane logarithmic control × positive window smoothing

The [hard persistence horizon](mrb_haar_continuum_hard_persistence_horizon_20261211.md) shows that the continuum rate tends to infinity faster than a logarithm. It can be strengthened quantitatively. With $\tau_* = h_*^2$ as in that result, put $\delta=h_*/\sqrt{\tau}-1>0$. There are positive constants $C_1,C_2$ such that for $\tau\uparrow\tau_*$,
$$
 C_1\log^3(1/\delta)\ \le\ I(\tau)\
     \le\ C_2\,\delta^{-2}\log^3(1/\delta).
$$
The lower bound is a uniform obstruction to making the Fourier magnitude too small across growing frequency bands, not a regularity assumption on the optimizing window. The upper bound uses positive compactly supported smoothing. The exact growth order remains open. This is a statement about the independent MRB Haar model, not deterministic MRB heights or irrationality.

Use the earlier notation
$$
 \begin{aligned}
 H(\mu)&=\frac1{\sqrt\pi}\int_0^\infty|\widehat\mu(u)|u^{-1/2}\,du,\quad
 h_*=\min_\mu H(\mu),\\
 a_{\tau,\mu}(x)&=c\,x^{-3/4}|\widehat\mu(\tau\sqrt{2\pi x})|,
 \qquad F(z)=\log I_0(z),\\
 L_\tau(S,\mu)&=\int_0^\infty F(Sa_{\tau,\mu}(x))\,dx,\quad
 I(\tau)=\sup_{S\ge0,\mu}\{S-L_\tau(S,\mu)\}.
 \end{aligned}
$$
The windows $\mu$ are probability measures on $[0,1]$, and $\tau$ below is in a fixed compact positive neighborhood of $\tau_*$.

## Uniform density of usable frequencies

Let $\phi(z)=\int e^{izt}\mu(dt)$. It is bounded by one in the upper half-plane, and $\phi(iU)\ge e^{-U}$ for $U>0$. The half-plane Poisson–Jensen inequality gives
$$
 \frac1\pi\int_{\mathbb R}\frac{U}{u^2+U^2}[-\log|\phi(u)|]\,du
              \le -\log|\phi(iU)|\le U.
$$
For an elementary justification, compose with the disk-to-half-plane Möbius map sending zero to $iU$. The disk circle mean of the logarithm is at least its value at zero by Jensen. Apply Fatou to the nonnegative negative logarithm as the disk radius tends to one; the boundary pushforward of the uniform measure is the displayed Poisson kernel. The transform is entire, so the real-line limits at every finite point are the actual values. In particular
$$
           \int_{-U}^{U}-\log|\phi(u)|\,du\le 2\pi U^2.
$$
The estimate applies to every window, including singular measures and windows varying with $U$.

Put $U=\log S/(16\pi)$. On a subset of $[U/2,U]$ of length at least $U/4$, one has $|\phi(u)|\ge S^{-1/2}$: the complementary length is at most $4\pi U^2/\log S=U/4$. Under $x=u^2/(2\pi\tau^2)$, this good subset has $x$-measure at least $U^2/(8\pi\tau^2)$. There the argument satisfies $S a_{\tau,\mu}(x)\gg S^{1/2}U^{-3/2}$. By [the Bessel expansion](https://dlmf.nist.gov/10.40), $z-F(z)=\frac12\log(2\pi z)+O(z^{-1})$ as $z\to\infty$, so the defect there is at least a fixed positive multiple of $\log S$. Elsewhere the defect is nonnegative. We have proved the uniform bound
$$
 \int_0^\infty\{Sa_{\tau,\mu}(x)-F(Sa_{\tau,\mu}(x))\}\,dx
       \gg(\log S)^3
$$
for all large $S$, allowing an infinite left side. The two powers from the number of rescaled frequencies and the one power from each Bessel defect give the cube.

Now choose a minimizing window $\mu_*$ with finite $H=h_*$. Its linear slope is $h_*/\sqrt\tau=1+\delta$. In $S-L_\tau(S,\mu_*)$ the linear part is therefore $-\delta S$. Taking $S=\delta^{-1}$ pays a constant and retains the cubic logarithm. This proves the lower bound, without evaluating the exact minimizer. It is stronger than testing arbitrarily many fixed bands, which only gives a superlogarithmic divergence.

## Truncated slope cannot fall far below the exact capacity

Write $H_U$ for $H$ truncated at frequency $U$. Uniformly over all windows, as $U\to\infty$,
$$
                 H_U(\mu)\ge h_* - O(\log U/U).
$$
To prove it, set $\varepsilon=K\log U/U$, with a sufficiently large absolute $K$, and contract the window affinely into $[\varepsilon,1-\varepsilon]$ with scale $\alpha=1-2\varepsilon$. Convolve with the sum of $k=\lfloor\varepsilon U/4\rfloor$ independent uniforms on $[-\varepsilon/k,\varepsilon/k]$. The new measure $\nu$ is a probability still supported on $[0,1]$. Its smoothing multiplier is bounded in absolute value by
$$
         \min(1,k/(\varepsilon |u|))^k
$$
by the Fourier transform of a uniform interval. Up to $U/\alpha$ the contribution to $H(\nu)$ is at most $\alpha^{-1/2}H_U(\mu)$. Beyond $U/\alpha$, ignore the original transform and integrate the displayed bound, giving $O(\sqrt U\,4^{-k})$. Thus $h_*\le H(\nu)\le\alpha^{-1/2}H_U(\mu)+O(\sqrt U\,4^{-k})$; choose $K$ so the tail is $O(U^{-2})$ and rearrange. Positivity and the control of support are essential, since a frequency cutoff itself need not define a valid window.

## Upper bound on the optimized rate

Let $X_U=U^2/(2\pi\tau^2)$. The same Bessel bounds give $0\le z-F(z)\le C\log(2+z)$ for all $z\ge0$. Consequently
$$
 \int_0^{X_U}\{Sa_{\tau,\mu}(x)-F(Sa_{\tau,\mu}(x))\}\,dx
     \le C U^2\log(2+S).
$$
Indeed $a_{\tau,\mu}(x)\le c x^{-3/4}$, and the possible extra $|\log x|$ near zero is integrable. On $[0,X_U]$ the linear term integrates to $S H_U(\mu)/\sqrt\tau$; outside it the cumulant is nonnegative. Choose $U=K'\delta^{-1}\log(1/\delta)$ with $K'$ large enough that the truncated slope is at least $1+\delta/2$ for every $\mu$. Then for all $S\ge0$,
$$
 S-L_\tau(S,\mu)\le-\tfrac12\delta S+C U^2\log(2+S).
$$
The maximum of the elementary right side is $O(U^2\log(U^2/\delta))$, giving the asserted upper bound. In contrast, the [two-height finite prime-band edge](dirichlet_two_height_optimal_phase_cutoff_log_edge_20261211.md) has only a single logarithm and an exact constant; compact frequency support removes the growing-band mechanism used here.
