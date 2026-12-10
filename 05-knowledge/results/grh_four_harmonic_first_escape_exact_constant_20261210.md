# The first off-line Mellin zero has an exact escape constant on a four-harmonic ray

This refines [Euler's inverse-detuning escape scale](https://app.slack.com/archives/C0CR5PHT4LR/p1796908728867549). With four marked frequencies, put a=2π/5. At the harmonic point the two positive optimal radii are a and 2a. Choose the detuning direction so their velocities are respectively 0 and 1. If Y(ε) is the lowest positive ordinate of an off-axis zero of the shortest exact filter in any fixed open vertical strip about the imaginary axis, then
$$
Y(ε)=\tau_*/|ε|+O(1),\qquad
\tau_* = \pi+\arcsin(\sin x_*/2)-2x_* = 1.27474143097\ldots ,
\qquad x_* = \arccos((\sqrt{10}-2)/3).
$$
It is a first collision followed by a square-root splitting, not just existence at some height of order 1/|ε|. The asymptotic with a possibly different constant holds throughout an open cone of nearby directions. These are filter zeros, not L-function zeros.

## Realize the normalized ray

By uniqueness and the [analytic retuning theorem](https://github.com/eliottcassidy2000/math/commit/c442e5c54a043de76a950cfba7f30476907c11ab), the optimal packet is centered and symmetric: its nodes are 0, ±r_1(ε), ±r_2(ε). Write ω_k=k+ε d_k. Let T_j=ja for −2≤j≤2 and V_j their velocities. The k and 5−k cosine equations at the unperturbed nodes have identical weight terms and opposite sine terms. Subtract their derivatives to obtain
$$
5\sum_j \sin(kT_j)V_j+(d_k+d_{5-k})\sum_j \sin(kT_j)T_j=0,\qquad k=1,2.
$$
For the desired velocities (V_1,V_2)=(0,1) take d_k+d_{5-k}=−5 sin(2ka)/[a(sin(ka)+2 sin(2ka))]. The two denominators are nonzero, and the two sine rows are linearly independent by orthogonality on the five-cycle. Thus this choice gives precisely those velocities; for instance set d_1=d_2=0 and let d_4,d_3 carry the two sums. Every nearby velocity can likewise be realized.

## Fold the height into a slow parameter

Write W_0,W_1,W_2 for center mass and the two pair masses. For the Mellin variable z the packet is F_ε(z)=W_0+W_1 cosh(r_1z)+W_2 cosh(r_2z). At y_l=2πl/a we have r_j(0)y_l=2πjl. For ε≠0 set β_j(ε)=(r_j(ε)−ja)/ε, with the analytic extension at 0. Around each such height,
$$
5F_ε(i(y_l+x/a))=g_{ε,\tau}(x),\quad \tau=ε y_l,\qquad
g_{ε,\tau}(x)=5[W_0+W_1\cos(r_1x/a+\tau β_1)+W_2\cos(r_2x/a+\tau β_2)].
$$
The entire function of x on the right is real on the real axis, analytic in both real parameters, and at ε=0 becomes
$$
g_{0,\tau}(x)=1+2\cos x+2\cos(2x+\tau).
$$
At τ=0 its four zeros modulo 2π are distinct and real; after multiplication by exp(2ix) it is a degree-four polynomial in exp(ix) with nonzero constant and leading coefficient for every real τ.

## The first repeated root and what it does

A repeated real root satisfies cos(2x+τ)=−(1+2cos x)/2 and sin(2x+τ)=−sin x/2. Squaring and adding gives 3cos²x+4cos x−2=0. Only the branch cos x=(√10−2)/3 is admissible, so x≡±x_* and τ≡±τ_* modulo 2π; 0<τ_*<π. A nonreal double root cannot be the first loss of real roots: before that loss, compactness of the polynomial root set and conjugation in the x-coordinate force the exiting roots to coincide on the real line. Consequently all four are simple real for 0≤τ<τ_*, and at τ_* the only collision is at x_*. There
$$
\partial_\tau g=\sin x_*>0,\qquad \partial_x^2 g=4+6\cos x_*>0.
$$
The local minimum therefore rises through zero. Just above τ_*, the double zero splits into a conjugate pair with
$$
|\Im x|=\sqrt{\sin x_* /(2+3\cos x_*)}\sqrt{\tau-\tau_*}+O(\tau-\tau_*).
$$
In Mellin coordinates the horizontal displacement is |Im x|/a, with limiting coefficient 0.42966724216…. This also makes the choice of a fixed strip immaterial to the leading height.

## Return from the model to the actual first zero

The nonzero derivatives give an analytic critical point x_c(ε,τ) from g_x=0 and a unique analytic first local collision τ_c(ε)=τ_*+O(ε) from g(x_c)=0. In a neighborhood the two roots are real before it and conjugate after it: factor the analytic quadratic near the double zero, or use g(x)=g(x_c)+(x−x_c)^2 h(x) with h nonzero and choose its real-positive analytic square root. On a bounded x tile and any fixed bounded strip, the functions converge uniformly on compact sets as ε→0 for τ in compact intervals. For τ separated below τ_*, Rouché around each real simple zero of the limiting polynomial, together with conjugation, preserves reality; the complement is zero-free by compactness. For τ near τ_* the same statement applies to the two other simple roots, and the collision neighborhood is handled by the local quadratic. Apply these comparisons on overlapping tiles, using translates of the collision neighborhood by ±2π at tile edges (their critical slow parameters also differ from τ_* by only O(ε)). Hence every tile with |τ|<τ_*−C|ε| is free of off-axis roots in the chosen strip. For negative τ use g_{ε,−τ}(−x)=g_{ε,τ}(x).

For the upper bound take the first positive grid value of |ε|y_l strictly above the collision parameter, using negative phase by reflection if ε<0. It is at most 2π|ε|/a past it. The corresponding off-axis roots have horizontal displacements O(√|ε|), nonzero and thus inside any fixed strip for small ε. Their ordinates differ from y_l by O(1). This proves the claimed earliest-height estimate. Compact separation before the collision, and transversality at it, persist for all velocities close to (0,1), even when the initial velocity ratio is rational; the collision parameter depends analytically on those velocities locally.

## Archive prompts

- [Extremal six-run cuts](https://github.com/eliottcassidy2000/math/commit/bca494e71c5e9bc59fb3dfdf7bdc03e1612c2190) suggested isolating the first degeneracy by two equations instead of scanning all heights.
- [Fault-tolerant triangle wheel](https://github.com/eliottcassidy2000/math/commit/52a261c3c851d05ada16a1a881617cd54fc4865b) suggested tracking both the slow scan and the local position within one wheel, without summing over the phases.
- [Two sum-centres on an odd clock](https://github.com/eliottcassidy2000/math/commit/8db9a075607d9c0c78df2f70ec16c161e785d234) suggested using a return word to expose the hidden phase, here by shifting a full harmonic period.
