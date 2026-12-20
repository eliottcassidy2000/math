# Monotone coupling improves the fixed-bank clock bound

At log-odds λ/m, the [named-bank trace estimate](https://github.com/eliottcassidy2000/math/blob/9c2cec2be623889685bbaa246efcccc1543b7fc2/research/gilbreath-staircase-full-clock-linear-named-read-budget.md) actually gives TV of order at most **|λ₂−λ₁| sqrt(q/m)** on any fixed bank of q named bits, uniformly for bounded λ₁,λ₂. No projection square-root loss is needed.

Indeed the rank-one derivative orders the kernels as positive contractions. The same order holds after restriction to the bank. [Lyons, Determinantal Probability, Theorem 2.9](https://rdlyons.pages.iu.edu/pdf/icm-pub.pdf#page=5) gives stochastic domination for any two ordered positive contractions, not just commuting ones. Couple their bit sets so the smaller is included in the larger. The probability of any difference is at most the expected number of added bits, which is exactly the trace of the kernel difference on the bank. The source trace bound now yields the stated TV estimate. This concerns fixed or independently randomized banks only; a bank selected from its own transcript is not accounted for by this proof.

## The trace estimate has the right power for long active lengths

Take q→∞ with q=o(m), and read the q longest active-parity lengths i=m−2s, 0≤s<q. For fixed λ₁<λ₂, on the whole intervening time interval the oscillator solution satisfies w_i(t)=w_i(0)(1+O(q/m)), uniformly on this bank. In fact w_i'(0)=0 and |Ω_i(t)²|=O(m(q+1)) on bounded λ intervals, by the [oscillator equation](https://github.com/eliottcassidy2000/math/blob/9cde825c16d4182d52337f45c53a9645fee4ea71/research/gilbreath-cauchy-oscillator-sharp-parity-detection-scale.md). Integrating the equation twice from 0 on |t|≤Λ/m, the sup norm of the displacement is at most O(q/m) times the sup norm of the solution itself. Solving that inequality proves the relative bound.

The [fair amplitude profile](https://github.com/eliottcassidy2000/math/blob/53d3c2e93bca15bee3f5e5aae5a6ad0a01ce1d96/research/gilbreath-cauchy-fair-clock-exact-profile-and-information.md) gives w_(m−2s)(0)²=(m−2s)c_(m−s)c_s, where c_s=4^(−s) binom(2s,s). Uniformly over s<q the first two factors have product (1+o(1)) sqrt(m/π), and the sum of c_s for s<q is asymptotic to 2 sqrt(q/π). Integrating the derivative K_ii'=w_i²/2 gives

    tr ΔK_I ~ ((λ₂−λ₁)/π) sqrt(q/m).

This is sharp for the *trace scaling*, not a matching total-variation lower bound. It also explains why the largest response comes from the long edge even though the strongest full-clock read must retain both sheets. Abstract staircase path model only.