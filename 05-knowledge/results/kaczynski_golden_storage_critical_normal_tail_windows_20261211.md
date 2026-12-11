# The golden storage critical windows are Gaussian-tail fractions

In the [two-transition gamma storage model](kaczynski_golden_storage_centered_stable_gaussian_transition_20261211.md), the limiting exponents do not say how much of the formal mean or variance is typically visible exactly at a transition. Both critical windows have an explicit answer.

Use its notation: M bins, rate α, depth L; S is one unnormalized discarded tail, μ=E S, σ²=Var S, W the normalized total loss, and a solves M P(Gamma(L+1,α)≤a)=1. For q=1,2 let c_q=1/I(α/(α+q)), I(y)=y−1−log y. Assume L/log M→c_q and
 s_q = [(α+q)a−(L+1)]/√(L+1) → s∈ℝ.
Then, with Φ the standard normal cdf:
 * At q=1, αMW/(Mμ)→1−Φ(s) in probability.
 * At q=2, (αMW−Mμ)/(√M σ) tends to N(0,1−Φ(s)).
In particular at L=c_q log M+o(√log M), the ratios are exactly one half: half the formal mean at freezing, and half the formal variance at onset of non-Gaussian fluctuations. Within a √log M window, putting L=c_q log M+δ√log M+o(√log M) gives s=δ(α+q)/(q c_q^(3/2)).

Proof. Denote the first discarded clock by U, with gamma density f_α; it satisfies a/L→1/(α+q) and Mf_α(a)→q as in the earlier proof. For any fixed p>0 let m_p=E S^p. Uniformly for U tending to infinity the mark approximation is S=e^(−γ−U)V(1+O(e^(−U))), with V independent of U and all moments finite. Under exponential tilt by e^(−pU) the clock is exactly Gamma(L+1,α+p). Thus at the corresponding p=q saddle,
  E[S^q 1_{U≥a}]/m_q → 1−Φ(s).
In the same window, with f_(α+q) denoting the tilted density, e^(qa) M m_q is asymptotic to
  e^(−qγ) E V^q · Mf_α(a)/f_(α+q)(a),
hence is of order √L, by Stirling at bounded standard deviation from the mean. The same mark approximation and the concavity bound Mf_α(a+y)≲exp((q+ε)y) give e^(pa) M E[S^p 1_{U≥a}]=O(1) whenever p>q: choose ε<p−q. On y<0 the analogous bound with q−ε holds. For p<q it gives e^(pa) M E[S^p 1_{U<a}]=O(1); the part with U below a fixed constant is superexponentially small as proved in the main note.

At q=1 the variance of the sum over U≥a is O(e^(−2a)), negligible against (Mμ)² since e^a Mμ is of order √L. The sum over U<a is O_p(e^(−a)): the number of such bins is tight, and clocks below a−R have probability vanishing as R grows by the gamma density bound. Each mark has a common tight law. The claimed fraction follows; normalizing the total gamma mass changes it by 1+o_p(1).

At q=2 the left part has expectation O(e^(−a)), negligible against √M σ, which is of order L^(1/4)e^(−a) by the q=2 moment scale. The truncated independent sum obeys Lyapunov, using the bounded scaled p moment above for any fixed p>2, and its variance is asymptotic to (1−Φ(s)) Mσ²: centering terms are negligible since μ²=o(m_2). As in the prior Gaussian proof total gamma normalization has vanishing error in this scale, using μ/σ→0.

Finally write m=L+1 and b_q=1/(α+q). The gamma density at a with a=m b_q+O(√m) has logarithm −m I(αb_q)+q(a−mb_q)+O(log m+((a−mb_q)^2/m)). The corresponding lower tail differs by a bounded multiplicative factor because the log derivative near this point tends to q>0. Monotonicity and matching this expansion at trial points a=mb_q+C√m first locate a within O(√m) in a window L=c_q log M+O(√log M), then determine its standardized limit from MF(a)=1. This proves the δ formula and the half fractions. These are gamma-model statements, not arithmetic uniformity in M.
