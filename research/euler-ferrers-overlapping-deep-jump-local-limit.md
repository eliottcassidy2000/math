# The local limit of the discarded Ferrers jump layers

The [sharp Lp estimates](https://github.com/eliottcassidy2000/math/blob/cee697f181d4b884223911ea42e4883f4d6beb95/research/gilbreath-ferrers-jump-truncation-sharp-lp.md) distinguish separated from overlapping windows. In the strongly overlapping regime, the discarded error has a limiting *spatial profile*, not just a norm estimate. Let δ=(3/8)^n, let E_m(v) be the sum of jump terms below depth m in the [exact superposition](https://github.com/eliottcassidy2000/math/blob/e37d38105a6a18cdedbcee469916d82be6f11310/research/gauss-ferrers-exact-pointwise-jump-superposition.md), and suppose n,m→∞ with δ3^m→∞. Then
```
E_m(v) / [δ(3/8)^m] → (16/9) q(v)^2
```
at every v in the open phase interval (1/3,1), using the right trace of q(v)=Q(v/3). Convergence holds in Lp on the whole phase interval for every finite p≥1. In particular every finite-p leading norm coefficient is the Lp norm of the same explicit profile. Potential lack of uniform convergence near a jump does not enter this result.

Proof. Write μ_m=Σ_{depth(t)>m} g_t δ_t/(3/8)^m for the normalized omitted jump-height measure. Each depth-m cell, of length 3·3^(-m), has mass ℓ·3^(-m) with ℓ=2/9. End boundaries carry no mass in μ_m. For a fixed v the exact divided kernel for t>v is the average over q in [q_-(t),q_+(t)] of
```
(4/a(v))[q−a(v)(t−v)/(3δ)]_+.
```
It vanishes for t−v≥3δ, uniformly for deep enough n. After dividing by δ, the mass of the relevant interval is uniformly bounded by O(1+3^(-m)/δ), by the cell count. Replace q by the right trace q(v): the error tends to zero by right continuity, because all heights in the integral are between q(v) and q(v+3δ). Replace a(v) by 1/2 at cost O(3^(-n)). The remaining kernel as a function of t on the forward interval is piecewise linear, has a bounded jump at v, and has total variation O(1) uniformly in δ. On each full cell the uniform measure (ℓ/3)dt and μ_m have equal mass, so their integrals differ by at most that mass times the kernel's oscillation on the cell. Summing gives O(3^(-m)), which vanishes after division by δ in this regime. The bounded kernel and the same interval count give a uniform dominator for all phases.

Finally the integral of the frozen kernel in t is δ·24 q(v)^2. Multiply by ℓ/3 to obtain (16/9) q(v)^2. For p=1 integrating recovers the leading constant previously computed from individual jumps. This is an exact scaling limit in the synthetic Ferrers spend model, not a statement about prime gaps.
