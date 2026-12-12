# A fixed short-increment window identifies the entire peel clock

**Proved.** Let a drift-free Poisson jump field have positive continuous Lévy density ν and positive continuous total density f on (0,∞), with finite positive total almost surely. Let g be nonincreasing and nonconstant, with no continuity assumed. Given total t, size-bias one jump and let r be the remaining total. It is enough that, for some ε>0,
$
\Pr(g(r)-g(t)\le u\mid t)=J(u)\qquad(0<u<\varepsilon)
$
for t in any dense subset of (0,∞). No agreement above ε and no shape for J are assumed. Nevertheless, up to positive affine changes of g, the only cases are the gamma logarithmic clock and the half-stable reciprocal clock, with their admissible exponential tempering. In particular the **full** conditional laws agree. This strengthens [the automatic regularization result](https://github.com/eliottcassidy2000/math/commit/144fd10d9cbbf2b97f2a18d509ed062f848abd53), which uses a common full law.

## 1. A dense short-window read still regularizes the clock

Put h(w)=wν(w). The conditional residual density is p(t,r)=h(t−r)f(r)/(tf(t)), by the [Poisson deletion formula of Perman–Pitman–Yor](https://www2.stat.duke.edu/~st118/sta941/PermanPitmanYor1992.pdf#page=4). It is positive and continuous away from the boundaries.

First adapt the [dense-total and flat-interval argument](https://app.slack.com/archives/C0CR5PHT4LR/p1797045926411179). The mass at zero is the limit of the common CDF as u decreases to zero. On a flat interval with left endpoint a>0, that mass is positive at a tested interior total but tends to zero along tested totals approaching a from the right, by the bound O(Φ(t−a)), with Φ(w)=∫₀ʷ h(z)dz. A flat interval starting at zero instead gives mass one; every tested total would then force g to be constant below it by positivity, contrary to nonconstancy. Hence g is strictly decreasing.

At a putative jump r₀ of g, use tested t>r₀ approaching r₀. The left endpoint of the missing increment interval is ℓ(t)=g(r₀+)−g(t), which is strictly positive, distinct for each t, and tends to 0. The local common law has ℓ(t) in its support, with an open gap immediately to its right, truncated at ε if necessary. Values assigned at r₀ carry no atom. Distinct ℓ(t) sufficiently close to zero are thus left endpoints of disjoint gaps of length at least min(ε/2, jump size) in the bounded observation window, impossible. Therefore g is continuous. The normalized p(t,·) converge in L¹ as t varies, by pointwise convergence off the moving endpoint and Scheffé’s lemma; by continuity of g their increment laws converge weakly. Every increment law is atomless, so equality on the short window extends from the dense set to all totals. For any one fixed total the increment support contains a nonempty interval (0,δ), so J is continuous and strictly increasing there.

At any r₀, choose a compact interval of t strictly above and close to r₀, with image [a,b] under g. On a sufficiently small neighborhood of r₀, all the differences g(r)−y with y in [a,b] lie in (0,δ), shrinking δ below ε if needed. Set M(s)=∫ₐᵇ J(s−y)dy. Then M′(s)=J(s−a)−J(s−b)>0, and
$
M(g(r))=\int_a^b\int_r^{g^{-1}(y)}p(g^{-1}(y),x)\,dx\,dy.
$
The right side is C¹ with strictly negative derivative: the differentiated kernel has separated arguments on a compact set. Inverting M gives g∈C¹, g′<0.

## 2. The germ forces a power speed, including a branch not excluded by support

Put A(t)=−g′(t) and Φ(w)=∫₀ʷ h(z)dz. If g(t−wₜ(u))−g(t)=u, then wₜ(u)∼u/A(t) and
$
J(u)\sim \Phi(w_t(u))/t\qquad(u\downarrow0).
$
For t>t₀, this forces A(t)≤A(t₀); otherwise the Φ ratio is at most 1 for all small u instead of tending to t/t₀. Any plateau would make the clock affine there, giving equal wₜ(u) at two interior totals and the identical contradiction. So A is strictly decreasing.

For c=A(t₀)/A(t), compare nearby totals on both sides of t. For all small u their inverse jump lengths bracket c wₜ₀(u). The Φ ratios at the bracketing totals tend to those totals divided by t₀. Sending them to t gives Φ(cw)/Φ(w)→t/t₀, since wₜ₀(u) sweeps an interval. The c for t near t₀ cover a neighborhood of 1; splitting any scale into roots yields the limit for every c>0. The limits are positive, multiplicative and nondecreasing, hence c^γ, with γ>0 by strict increase near 1. Therefore A(t) is proportional to t^(−p), p=1/γ>0. Rescale g to make the proportionality constant 1. Unlike the full-law proof, a bounded g at zero (p<1) is not yet ruled out.

## 3. Large totals bring every physical jump into the short window

On a possibly smaller interval (0,ε), J has a positive continuous density k by changing variables at a fixed total with increment range covering that interval. For L=log h and K=log k the mixed log derivative cancels all one-variable terms. On the open set u=g(r)−g(t)<ε it gives, in distributions,
$
L''(d)=d^{-2p}C(q)K''(d^{1-p}D(q)),\qquad
d=t-r,\quad q=r/t,\quad C(q)=q^{-p}(1-q)^{2p},
$
where D(q)=∫_{q/(1−q)}^{1/(1−q)} x^(−p)dx. This formula follows by smoothing the continuous logarithms and pulling back their derivatives by the smooth submersions d and u; the chain-rule sign uses ∂ₜ∂ᵣ log h(t−r)=−L″ and ∂ₜu=−g′(t). For p≠1 the right side as a distribution in d varies continuously in q on every interior rectangle in the open set, so the formula can be used at each fixed q. D is positive, strictly decreasing (a unit interval slides to the right), and tends to 0 as q→1.

* For p=1, u=−log q. Test the identity against any compact q-test supported near 1 and normalized to have integral 1. The right side separates d^(−2) from a single distribution pairing, so globally L″=a/d². Integrating twice, and using γ=1, gives h(d)=C exp(−θd). Indeed, integrability at 0 and the index of Φ fix the log-power to zero.
* For p≠1, compare q with a fixed q₀ in the formula. Since d^(1−p) sweeps the positive ray, K″ obeys a constant-multiplier dilation law on its germ, for every dilation in a neighborhood of 1, wherever both arguments lie in the window. Differentiating the law at scale 1 (the multiplier C(q₀)/C(q) is smooth in D(q)/D(q₀)) gives the Euler equation for distributions on (0,ε). Thus K″ is zero or a nonzero constant times u^η. If zero, then L″ vanishes on the entire positive ray by taking q near 1 for any given d, yielding index γ=1, a contradiction. Otherwise C(q)D(q)^η must be independent of q: for each pair of q choose d so that both arguments lie in the window. Because D(q)∼(1−q)^p at q→1, necessarily η=−2. At q→0, D(q) tends to 1/(1−p) if p<1 and is asymptotic to q^(1−p)/(p−1) if p>1. The first case cannot cancel the factor q^(−p) in C. In the second case the combined exponent is p−2, so p=2. This gives L″=a/d² globally, by taking q close to 1 on any compact d-interval. Now γ=1/2, so h(d)=C d^(−1/2) exp(−θd).

Lévy integrability forces θ>0 in the gamma case and θ≥0 in the half-stable case. Substituting the gamma total density (proportional to t^(C−1)e^(−θt)) and the half-stable total density (proportional to t^(−3/2)e^(−πC²/t−θt)) gives full increment densities C e^(−Cu) and C u^(−1/2)e^(−πC²u), respectively, for the normalized clocks. Both integrate to 1. The total densities follow by direct Laplace transform from the corresponding Lévy densities.

## Scope and connection

The hypothesis is an exact common CDF on a fixed nonempty increment window on a dense set of totals, not agreement of a finite set of quantiles or just the leading small-u asymptotic. The difference between the physical jump d and the observed increment u is crucial: moving both ends of a fixed physical jump to large total drives u to zero. The window is local in one coordinate, but it probes every distance in the other. The latest [averaging over logarithm branches in sampled transitions](https://github.com/eliottcassidy2000/math/commit/7278f85dbcdb8c500cd0958f57fea5cba822ce3d) offers a complementary instance: the coordinate taken as local, rather than the raw parameter, decides how much is visible.
