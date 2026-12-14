# Exact second logarithmic coefficient in the cubic late-bank saving

[Ramanujan's rank correction](https://github.com/eliottcassidy2000/math/blob/e0535080acf988d266681d4ca862f616d5630ce8/research/ramanujan_gilbreath_anchor_cubic_log_correction_cancels.md) cancels the first logarithmic term, leaving an O(h/log²x) error. Keeping the actual smooth prime density in [Hadamard's mixability construction](https://github.com/eliottcassidy2000/math/blob/9769ec272a53f96701b60414a831608c72db806f/research/gilbreath_late_anchor_exact_cubic_constant_complete_mixability_20261214.md) gives the next coefficient, with matching upper and lower bounds. Write x=P^(1/3), L=log x, h the eligible prime count through x, and m the full eligible prime count up to the late corridor's square-root threshold as in those papers. For fixed wheel the optimal count is
```
m/2 − h [γ + κ/L² + O(L^−3)],
γ = (t+2s)/6 = 0.4207171862…,
κ = a(t−4s)/12 = 0.0652136416…,
t=e^a, s=e^(−2a), (1−a)e^(3a)=1+2a, a>0.
```
In fact the smooth-density formula below approximates the saving to O_M(h/L^M) for any fixed M. This is the all-factor pre-corridor bank, not the universal distinct-incidence model.

## Smooth saturated coupling
Put v=q/x and use the finite measure dμ(v)=x dv/(L+log v) above v_0=x^(−1/2). Choose a_L near a so that
```
∫_[e^(−2a_L),e^(a_L)] log(v) dμ(v) = 0,
s_L=e^(−2a_L), t_L=e^(a_L).
```
Existence and uniqueness in a neighborhood follow by the implicit function theorem after dividing the equation by x/L: at L=∞ the derivative is a(t−4s)>0. Choose b_L>t_L by μ([t_L,b_L])=2μ([v_0,s_L]); it tends to t+2s.

The middle log distribution has increasing density proportional to e^u/(L+u) on [−2a_L,a_L], with mean zero. [Wang–Wang, Corollary 2.9](https://sas.uwaterloo.ca/~wang/papers/2011Wang-Wang-JMVA.pdf#page=13) gives an exact three-way coupling with log sum zero. For the outer coupling, pair v in [v_0,s_L] with two copies of z(v) determined by μ([t_L,z(v)])=2μ([v,s_L]). This exactly uses the required marginals. The product v z(v)^2 is increasing in v: logarithmic differentiation reduces the sign to
```
z/(L+log z) > 4v/(L+log v).
```
The function y/(L+log y) is increasing on [v_0,b_L]; it suffices to check at t_L,s_L, where the claim follows for large L from t>4s. Thus the product is at most s_L t_L²=1. Randomizing the coordinate positions makes the full triple coupling have three equal marginals μ restricted to [v_0,b_L] and normalized. The clipped weight of each triple is exactly one: 0+1/2+1/2 in the outer case, and one by the zero log sum in the middle. If f(v)=1/2−w(v) is its deficit from pairing, then
```
A_L := ∫ f(v) dμ(v) on [v_0,b_L] = μ([v_0,b_L])/6.
```

## Transfer to actual prime ranks
The [prime number theorem with classical error](https://arxiv.org/pdf/2105.05317#page=2) gives interval-count errors O(x exp(−c√L)) uniformly for normalized endpoints in [v_0/2,O(1)], with fixed-wheel changes O(1). Partial summation against bounded monotone f shows that the actual total deficit is A_L+O_M(h/L^M), the primes below v_0 x adding O(√x). The [all-arity clipped dual](https://github.com/eliottcassidy2000/math/blob/a3221a05821b6a1b0afd9a209a8ee8ea337b339c/research/hardy_gilbreath_late_anchor_exact_dual_all_arities_20261214.md) applies with a_L as well (it is in a compact positive interval). This gives the lower bound on anchor count.

Conversely shrink all three coordinates of the smooth coupling by 1−ε with ε=L^(−M), and retain a 1−3ε fraction of its mass. The shrunken density relative to μ is at most 1/(1−ε), so the retained marginals are below the actual smooth prime supply by a multiplicative margin ≥ε. Divide the shrunken interval into equal size cells with mesh comparable to ε². Rounding coordinates up to their cell endpoints perturbs the product by O(ε²), smaller than the margin 1−(1−ε)^3. Each cell has expected supply ≫h ε², so the margin exceeds the uniform PNT error. Floor each discrete triple-type count; cell demand never exceeds the actual number of primes, and O(ε^−6) lost rows is negligible compared to hε. Assign distinct primes and pair unused primes below the cap, with at most O(1) singleton exceptions at the square-root endpoint. This realizes a saving A_L+O_M(h/L^M), proving the smooth-density formula.

## Coefficient
For fixed b near a, use the clipping parameters e^(−2b), e^b and write I_j(b)=∫_0^∞ f_b(v)(log v)^j dv. Expanding x/(L+log v) and h gives the normalized deficit
```
D0(b) + D1(b)/L + D2(b)/L² + O(L^−3),
D0=I0=(e^b−e^(−2b))/(6b),
D1=−I1−I0=−∫_[e^(−2b),e^b] log(v) dv/(6b),
D2=I2+I1−I0.
```
These expansions are uniform near a: first omit v<L^(−6), then expand the denominator, using integrability of every fixed log moment; the omitted portion above v_0 contributes O(L^−6) relatively. Integration by parts gives the displayed D1. At b=a, D0'=0 and D1=0, D0''=(t−4s)/(6a), D1'=−(t−4s)/6. Another integration by parts gives D2(a)=∫_s^t log²(v)dv/(6a)=a(t−4s)/6. Expanding the middle mean equation gives a_L=a+a/L+O(L^−2), since the derivative of ∫_s^t log v dv is a(t−4s), and ∫_s^t log²v dv=a²(t−4s). Substitution yields D2(a)+aD1'(a)+(a²/2)D0''(a)=a(t−4s)/12. This controls an actual optimum, not just the clipped dual or the first rank correction.

## Third coefficient and an exponential transfer error

[Hadamard's independent moving-threshold calculation](https://github.com/eliottcassidy2000/math/blob/dd835b29b0728ebb7f725da70a72d85602b94439/research/gilbreath_late_anchor_next_log_term_moving_mixability_20261214.md) yields the same second coefficient. The smooth formula actually gives the third one as well:

    saving/h = γ + κ/L² + κ₃/L³ + O(L⁻⁴),
    κ₃ = a(t−4s)/2 − a²(t+8s)/18 = 0.278487252978386… .

For verification write C=t−4s, B=t+8s and J_j(b)=∫_[e^(−2b),e^b] (log v)^j dv/(6b)=I_j+j I_(j−1) for j≥1. The unoptimized third coefficient is D3=−I3−I2+I1−3I0=−J3+2J2 at the root. At b=a, J1=0, J2=aC/6, J3=(a²B−3aC)/6, D2'=aB/6−C/3, D1''=−B/6+C/(6a), and D0'''=B/(6a)−C/(2a²). Inserting a_L=a+a/L+O(L⁻²), the unknown coefficient of L⁻² in a_L cancels because a D0''+D1'=0. The result is D3+a D2'+a²D1''/2+a³D0'''/6, giving the displayed κ₃. For the expansion remainder one can omit v<L^(−8) before termwise integration.

Moreover the error in replacing actual prime packing by the unexpanded smooth formula is O(h exp(−c₁√L)) for some c₁>0. In the transfer proof take ε=exp(−c₁√L), with c₁ sufficiently small relative to the PNT constant. The per-cell margin is then of order hε³, still larger than the uniform prime-counting error for those cells. The floor loss ε⁻⁶ is negligible compared with hε. Lower bound and pairing rounding retain the same error. This is an error for the implicit formula, not for a truncation of its inverse-log expansion.
