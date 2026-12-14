# The nonzero next logarithmic term of the optimal late anchor bank

Use the [exact leading cubic constant](https://github.com/eliottcassidy2000/math/blob/9769ec272a53f96701b60414a831608c72db806f/research/gilbreath_late_anchor_exact_cubic_constant_complete_mixability_20261214.md), [all-arity clipped dual](https://github.com/eliottcassidy2000/math/blob/a3221a05821b6a1b0afd9a209a8ee8ea337b339c/research/hardy_gilbreath_late_anchor_exact_dual_all_arities_20261214.md), and [Ramanujan's vanishing first log correction](https://github.com/eliottcassidy2000/math/blob/e0535080acf988d266681d4ca862f616d5630ce8/research/ramanujan_gilbreath_anchor_cubic_log_correction_cancels.md). Keep the *moving* prime density instead of transforming it to uniform and dropping the second rank correction. The result is a matching upper and lower formula to any fixed inverse-log precision.

Let x=P^(1/3), L=log x, h=π(x), m the number of eligible primes in the all-factor late-corridor model (fixed wheel, corridor width o(log P)). Write B_opt for its minimum number of product anchors strictly below P. Then
```
m/2 − B_opt = γ h + β h/L² + O(h/L³),
γ = (t+2s)/6 = 0.42071718617165…,
β = a(t−4s)/12 = 0.065213641598745…,
t = e^a,  s = e^(−2a),  (1−a)t=(1+2a)s,  a>0.
```
Thus the first correction relative to the actual prime count vanishes, but the second is positive and nonzero. This concerns a logarithmic correction at the cubic scale, not the much smaller isolated four-factor scale.

## Moving exact continuum formula

Set v0=x^(−1/4) and dν(v)=x dv/(L+log v) for v≥v0. For b near a define s_b=e^(−2b), t_b=e^b. Let b=b_L be the local root of
```
 ∫_(s_b)^(t_b) log(v) · dν(v) = 0.
```
Existence and smooth dependence on 1/L follow from the implicit function theorem: at L=∞ the normalized integral has derivative a(t−4s)>0. Define w_b(v)=1/3+clip(log v,−2b,b)/(6b) and F_b(v)=1/2−w_b(v). For every fixed M>0,
```
 m/2 − B_opt = ∫_(v0)^(t_b) F_b(v) dν(v) + O_M(h/L^M).             (1)
```
In particular one may Taylor-expand its finite-interval moments to any fixed order. The lower bound on B_opt follows by the all-arity dual exactly as before: at most three positive weights in any anchor for large x uniformly in b near a; if there are three, upper clipping cannot increase their total past one. The sum of deficits F_b over all prime sizes differs from the integral by O_M(h/L^M), using the effective de la Vallée-Poussin prime number theorem (partial summation for the bounded monotone weight); the primes below v0x=x^(3/4) and the fixed wheel are negligible at every fixed inverse-log precision.

For the reverse inequality construct continuum triples under ν. Middle sizes v∈[s_b,t_b] give log density proportional to e^u/(L+u) on [−2b,b], increasing for large L. Its mean is zero by definition. This is the upper endpoint of the three-fold complete-mixability mean interval; [Wang–Wang, Corollary 2.9](https://sas.uwaterloo.ca/~wang/papers/2011Wang-Wang-JMVA.pdf#page=13) couples three copies with log-sum zero. Hence a continuum mass ν([s_b,t_b])/3 of middle triples fits exactly.

Match low sizes v∈[v0,s_b] in descending order to two high sizes y(v) in ascending order, defined by
```
 ∫_(t_b)^y dν = 2∫_v^(s_b) dν .
```
Then y'=-2(L+log y)/(L+log v). The derivative of v y² is positive: y/v≥t_b/s_b→t³=8.57… , while 4(L+log y)/(L+log v)≤16/3+o(1) (y stays bounded and L+log v≥3L/4). Thus v y²≤s_b t_b²=1. This supplies ν([v0,s_b])/1 triples. Dividing their total by two gives the anchor saving, since each triple replaces a pair plus half a pair. That equals the integral in (1): low items have deficit 1/2, and the middle mean-zero identity makes the middle deficit exactly 1/6 per item.

### Real-prime rounding at arbitrary fixed log precision

Fix M, put ε=L^(−M−2), and scale all coupled normalized sizes by ρ=1−ε, creating log-product slack 3|log ρ|. On the support v≥v0 and bounded above, the density of available scaled sizes relative to the pushforward of ν is
```
  ρ (L+log v)/(L+log v+log ρ) = 1−O(ε)
```
uniformly. Keep only a 1−3ε proportion of the coupled measure. Partition the scaled log range into bins of width between ε/4 and ε/2 (adjust the equal subdivision to the endpoints). Using the effective PNT at both endpoints, every bin's available prime count is its ν-mass times 1+O(L ε^−1 exp(−c sqrt L)); the two endpoints are comparable, and their log sizes as primes are ≥(3/4+o(1))L. The exponentially small relative error is uniform even in the lowest bins. Fixed-wheel exclusions are negligible there too. Therefore the 1−3ε fraction fits within every bin's prime supply, including any bin straddling the coupling endpoints. Round each triple-bin mass down to an integer; there are polynomially many cells in L, hence the lost number is negligible. Each cell that supports a scaled triple can take arbitrary distinct assigned primes from its bins: the log rounding error is at most 3ε/2, less than the scaling margin. If a triple uses one bin twice, use two distinct primes assigned to those slots. Pair all unused primes below sqrt P, reserving O(1) possible outliers. The entire procedure loses O(εh) plus a polylogarithmic count, proving (1) at the stated precision. No short-interval theorem beyond the effective PNT is needed for these logarithmic bins.

## Coefficient extraction

Let M_j=∫_s^t (log v)^j dv at b=a; M_1=0 and M_2=a²(t−4s) by integration by parts. For the density write x/(L+log v)=(x/L)(1−(log v)/L+(log v)²/L²+…), with the integrable cubic log moment controlling the remainder above v0. Write D_j(b)=∫_0^(t_b) F_b(v)(log v)^j dv. At a,
```
D_0=γ,    D_1=−γ,    D_2=2γ+M_2/(6a),
D_0'=0,   D_0''=a(t−4s)/(6a²),   D_1'=M_2/(6a²).
```
The identities follow by parts since F_b is continuous with slope −1/(6bv) on the middle interval only and by differentiating through that interval. The implicit root gives b_L=a+a/L+O(L^(−2)), since the first shift is M_2/[a(t−4s)]=a. Therefore (1) is
```
 (x/L) [ γ + γ/L + (2γ + M_2/(12a))/L² + O(L^(−3)) ].
```
Finally π(x)=(x/L)(1+1/L+2/L²+O(L^(−3))) by the effective prime number theorem. Substitution gives β=M_2/(12a), as claimed.

This is the all-factor late bank, with anchors strictly below all targets. It does not apply to the universal bank whose code words must remain distinct, and it does not identify a live Gilbreath mark.
