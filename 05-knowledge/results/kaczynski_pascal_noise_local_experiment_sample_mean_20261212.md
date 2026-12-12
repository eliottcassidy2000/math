# The Pascal noise experiment has a sharp sample threshold

2026-12-12. [Gauss's single-rank likelihood ratio](https://github.com/eliottcassidy2000/math/commit/9443f11fcf16216d5e2bc8eab358b0be567df3a0) concerns one draw from the normalized frontier. Here are the sharp constants when repeated independent draws are available. This is a statistical experiment on the frontier distribution, not an assertion about how a real tree is sampled.

Fix Δ≥2. Let S_n be the sum of n uniform dice on 0,...,Δ−1, with individual mean μ and variance σ²=(Δ²−1)/12. Under hypothesis i, an observation has law S_n+L_i, where L_i is an independent bounded integer shift with mean m_i. The two shifts may have different supports. If N/n→t in (0,∞), then the minimum equal-prior error for N observations converges to
```
          Φ(−|m_1−m_0| sqrt(t)/(2σ)).
```
The midpoint sample-mean test attains the bound if m_0≠m_1. With different means, N=o(n) is asymptotically powerless and N/n→∞ is consistent. With equal means every test at N=O(n) is asymptotically powerless. For Euler's noise mixture this mean difference is precisely |θ_1−θ_0| times the boundary mean gap: even budgets cannot be distinguished; a large but finite odd budget has a proportionally weaker signal.

## Why no shape statistic beats the mean at the first scale

Denote the dice mass by p_n. Restrict x to |x−nμ|≤sqrt(C n log n); by an elementary exponential Markov bound C can be chosen so large that either hypothesis leaves this window with probability O(n^(−5)). For such integer x, choose the exponential tilt parameter z so the tilted mean is x. It satisfies z=(x−nμ)/(nσ²)+O((x−nμ)²/n²) by Taylor expansion of the finite single-die moment generating function.

Uniformly for every bounded integer l in either shift support,
```
                 p_n(x−l)/p_n(x) = exp(zl) · [1+O(1/n)].
```
To see this, write the ratio of tilted masses at offsets −l and 0 from the tilted mean. Their Fourier inversions differ by a factor exp(ilt)−1 in the integral. The linear term ilt integrates to zero against the even reference Gaussian. The remaining quadratic error integrates to O(n^(−3/2)); the linear term multiplying the characteristic-function approximation error also integrates to O(n^(−3/2)), using the uniform bound O(n|t|³ exp(−c n t²)) as in the [tilted Pascal prefactor](kaczynski_pascal_frontier_sharp_tilted_prefactors_20261212.md). The tilted central mass is of order n^(−1/2), so the quotient error is O(1/n). Restoring the tilt gives exp(zl).

Write P_i(x)=Pr(S_n+L_i=x). On the window both masses are positive and
```
 H_n(x) = P_1(x)/P_0(x)−1
        = (m_1−m_0)(x−nμ)/(nσ²)
           + O((1+(x−nμ)²/n)/n).
```
Extend H_n by zero outside the window. Its mean under hypothesis zero is O(n^(−5)) because inside it is exactly the mass difference. It is uniformly O(sqrt(log n/n)), and its variance is (m_1−m_0)²/(nσ²)+o(1/n), by the display and the bounded fourth moment of (S_n−nμ)/sqrt(n). Thus under hypothesis zero, for N/n→t the sum of H_n converges to a normal with mean zero and variance I=t(m_1−m_0)²/σ², by the bounded triangular-array CLT. The sum of H_n² converges in probability to I, as its variance is at most max H_n² times the bounded sum of second moments. The sum of cubic remainders in log(1+H_n) tends to zero by the same maximum bound. Up to an event of probability o(1), this is the true log-likelihood ratio, which therefore tends to N(−I/2,I). The inverse likelihood under hypothesis one gives the reflected normal. A zero threshold for the log-likelihood ratio is the optimal equal-prior test and gives the stated error if I>0.

If I=0, or N=o(n), the squared Hellinger distance of one pair is bounded by E_0[H_n²] plus both tail masses; independence bounds the squared Hellinger distance on N observations by N times this quantity. This tends to zero in the stated powerless regimes. The mean test now follows directly from the ordinary CLT for the N independent dice sums and bounded shift variables, and for N/n→∞ from Chebyshev. This also shows why the first nontrivial statistical scale ignores all boundary moments except the mean.
