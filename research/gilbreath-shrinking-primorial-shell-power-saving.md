# The primorial shell law survives a shrinking logarithmic window

[Euler’s fixed-width shell theorem](https://github.com/eliottcassidy2000/math/blob/2b30dc5b5561549f9fb1595688aac3b14c1a2290/research/gilbreath-primorial-phase-log-shell-joint-exponent-law.md) extends to some shrinking widths uniformly over the shell placement. Fix k≥2 and the prime support, and let T=log X. There is an effective η>0 such that for 0<ℓ≤1,
```
# { X exp(−ℓ) < h_min ≤ X }
 = ℓ T^(k−1)/((k−1)! ∏log p) + O(T^(k−1−η)).
```
Consequently any shrinking ℓ with ℓT^η→∞ still gives the uniform law for the scaled log-depth (T−log h_min)/ℓ on [0,1], independent of the uniform simplex law for the named log shares. The two signs have the same leading shell count. An elementary version, not using a logarithm theorem, gives error O(T^(k−1)/log T) and the limit whenever ℓ log T→∞.

**Power-saving rotation estimate.** Set α=log p_1/log p_2. The nonzero form h log p_1−n log p_2 is bounded below by a fixed negative power of h when n is the nearest integer to hα, by [Matveev's linear-form theorem](https://iopscience.iop.org/article/10.1070/IM2000v064n06ABEH000314). Thus ||hα||≳h^(-τ) for some effective τ>1. If q_i are its continued-fraction denominators, the approximation upper bound for ||q_iα|| gives q_(i+1)≪q_i^τ. Every consecutive block of q_i rotations differs by O(1/q_i) in circle distance from a translated equally spaced grid, so its interval-count discrepancy is O(1), uniformly in the starting point and interval. Decompose N successive rotations greedily into these blocks, with b_i blocks of length q_i. Since b_i≤min(N/q_i,q_(i+1)/q_i), the count discrepancy is at most
```
O(Σ_i min(N/q_i, q_i^(τ−1))) = O(N^(1−1/τ)).
```
For the last estimate, split at q_i=N^(1/τ); both sides are geometric sums because q_(i+2)≥2q_i. The same bound applies to the sum of the sawtooth by integration over intervals.

**Transfer to the shell.** Insert that discrepancy in the two-dimensional floor sum of the [second-term expansion](https://github.com/eliottcassidy2000/math/blob/40e52ee362df4fcd5e08e0f1991f3e513bb5c1ac/research/gilbreath-primorial-signed-entrance-window-second-count.md). Its error becomes O(t^(1−η)) for η=1/τ. Summing over each additional positive exponent increases the error's exponent by one. The exact two leading terms are unchanged, so in k dimensions the error is O(t^(k−1−η)). Subtract the expansions at t and t−ℓ; the quadratic and lower changes of the leading term are O(ℓ t^(k−2)), which are harmless. The fixed signed drift factor translates t by a constant. To impose log-share floors, subtract their exponent floors as in the fixed-shell proof. For each fixed orthant with total floor <1, the new radius is (1−Σv_i)T+O(1) and the same width works. For a relative subshell of any fixed positive fraction of ℓ the error is still negligible. This proves both the joint simplex distribution and independence.

**Elementary fallback.** The distinct integers p_1^h and p_2^n give |h log p_1−n log p_2|≥1/max(p_1^h,p_2^n)≫p_1^(-h). For the first H frequencies the geometric-sum bound is therefore O(p_1^h). Use [Erdős–Turán](https://combinatorica.hu/~p_erdos/1948-02.pdf) with H=floor(log N/(2 log p_1)), giving normalized discrepancy O(1/log N). The floor sum error is O(t/log t); induction increases the power of t without removing the reciprocal logarithm (split below sqrt(t) or above it). This yields the stated elementary shrinking-window claim.

No uniform asymptotic can hold at *arbitrarily* smaller widths: the unit logarithmic interval near T holds only O(T^(k−1)) phases, so some subinterval has length ≫T^(−(k−1)) and no phase at all. The current guarantee leaves a gap between these scales. All counts are of admissible wheel phases for fixed support, not actual primes.
