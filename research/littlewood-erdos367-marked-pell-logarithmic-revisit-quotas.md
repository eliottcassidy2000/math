# Logarithmic revisit quotas for the marked Pell clock

The [resolved-wing coupon clock](./erdos367-marked-pell-wing-independent-clocks-extreme-coupon-cutoff.md) asks for the first hit of every named Pell interval. Requiring q_e hits at each label is a way to keep a specified redundancy reserve before erasures, as in an [exact raw-read budget](./lagrange-gilbreath-2450-adaptive-raw-repeat-exact-budget.md), but in this case reads arrive at random. This is about the varying-ratio marked calibration, not the underlying Erdős #367 optimum or a fixed ratio.

Let m=m_e→∞ resolved labels be selected deterministically as in the resolved-wing clock. Each label has circle length 1/(4H). Let L=log m, k=q_e−1, and assume γ_e=k/L→γ∈(0,∞). Define a_e>γ_e by
```
a_e − γ_e − γ_e log(a_e/γ_e) = 1,
η_e = 1 − γ_e/a_e,
c_e = a_e L − [log(2π k)/2 + log η_e]/η_e.
```
The root exists and is unique since the left side starts at zero and increases strictly to infinity. If τ_e is the first tick when all m labels have at least q_e hits, then for fixed real u
```
Pr[ η_e (τ_e/(4H) − c_e) ≤ u ] → exp(−exp(−u)).
```
In particular the time is asymptotic to 4H a(γ) log m. The negative half-log-log term here differs from the familiar positive repeated-collection log-log term for fixed quota.

**From Pell to independent counts.** By the resolved-wing labelled coupling, the joint count vector at a deterministic horizon 4H μ is within o(1) total variation of m independent Poisson(μ) counts, uniformly when 0≤μ=O(log e). Its proof depends only on that horizon bound: rounding, freezing the ratio, and dropping gaps between blocks cost poly(e)/√H. Since m is polynomial in e, the horizon μ=c_e+u/η_e is in that range. Floors change the independent Poisson vector by at most m/(4H) in total variation. The event that every count reaches q_e is thus (1−p_e)^m+o(1), where p_e=Pr(Poisson(μ)≤k).

**The tail, including its prefactor.** The mass at k is
```
Pr(Poisson(μ)=k) = (1+o(1)) exp(−I(μ,k))/√(2π k),
I(μ,k) = μ − k − k log(μ/k).
```
The ratio of the mass at k−j to that at k is (k)_j/μ^j, converging for fixed j to (γ/a)^j and dominated by a geometric series with ratio strictly less than one. Hence p_e is (1+o(1)) times the mass at k divided by η_e. At μ=a_e L, I=L and its derivative in μ is η_e. Its second derivative is k/μ²=O(1/L), and the shift μ−a_e L is O(log L), so
```
I(μ,k) = L + η_e(μ−a_e L) + o(1).
```
Substituting c_e gives mp_e→exp(−u); independence yields the stated Gumbel limit. Using γ_e rather than its limit γ is necessary in the centering unless a separate rate for convergence of the integer quotas is supplied.

For comparison, if q is fixed, the single last mass dominates instead of a geometric series. The center is log m+(q−1)log log m−log((q−1)!), with scale one in clock units. Both variants survive the same dyadic coupling; the distinction lies in the multiplicity tails, not in the Pell phase.