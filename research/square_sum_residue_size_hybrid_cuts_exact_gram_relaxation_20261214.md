# Exact hybrid size–residue cut capacity from the radial Gram mixture

Fix an odd center C and an inert prime p|C (that is, (2/p)=−1). Consider cuts that use the square type modulo p *and* the macroscopic root size x=t/M, with a fixed piecewise-constant binary size rule for each type. Use the [marked physical equidistribution theorem](https://github.com/eliottcassidy2000/math/blob/c127222505ec8146cceafbd8bff8e5ce14637501/research/square_sum_inert_prime_primitive_mark_equidistribution_exact_cut_weights_20261214.md) and the [radial kernel](https://github.com/eliottcassidy2000/math/blob/f816b761b24f883ce7f22115459dfe0af245911a/research/square_sum_actual_conflict_radial_density_all_tangents_20261214.md). They give an exact variational answer for fixed size–type cuts. It can be strictly better than the optimal residue-only cut when there is a deep zero type.

Let ρ be the physical fraction of jointly-zero edges. It is zero when v_p(C)=1; otherwise it is κ_(C/p²)/(pκ_C). For distinct square types a,b write w_ab for the nonzero-cone unordered weights of the marked theorem, normalized to sum to one over unordered pairs. The exact supremum of the limiting crossing fraction in this hybrid class is
```
1/2 − (1/2) min_{m∈[-1,1]^types} [
             ρ m_0² + (1−ρ) Σ_{a<b} w_ab m_a m_b ] .
```
All nonzero types may be taken at ±1 in the minimization. The only potentially fractional coordinate is the zero type. Thus **at valuation one adding macroscopic size to the residue query cannot improve the optimal residue cut**. At higher valuation there can be a genuine improvement, achieved in the limit by splitting only the zero type into fine size bands. This is not a statement about completely unrestricted discrete MaxCut.

## A mixture of independent size pairs, not merely a sign bound

The normalized ordered radial kernel is a positive mixture of product distributions in x,y. Indeed write
```
K(x,y)=π^(−1/2) ∫_0^∞ t^(−1/2) exp(−t x²)exp(−t y²) dt,
J(t)=∫_0^1 exp(−t x²) dx.
```
After normalizing, the mixing density is proportional to t^(−1/2)J(t)², and at fixed t each endpoint independently has density exp(−t x²)/J(t). Conditional on each distinct type pair, the marked theorem gives this same normalized kernel by its sector statement. The zero–zero edge class also has it: that class is the radial law at the scaled center C/p² on the same normalized unit square.

For sign functions s_a(x), let m_a(t) be their means under the conditional endpoint law. For an edge of type a,b the expected sign product at fixed t is m_a(t)m_b(t); for zero–zero it is m_0(t)². These vectors always belong to the cube. This proves the upper bound by minimizing separately at every t. All intertype signs with nonzero type can be rounded to endpoints without increasing the objective, because it is separately affine in each of those coordinates.

Conversely for any fixed vector m in the cube, divide [0,1] into increasingly fine equal bins. In every bin color a proportion (1+m_a)/2 positively on type a. Against each continuous Gaussian weight these signs converge weakly to the constant m_a. Dominated convergence in the mixing probability then realizes the cube value arbitrarily closely by finite size bands. Thus the upper bound is the exact supremum. Only the zero type needs such bands once the other signs are rounded.

## Explicit improvement at p=11 with 11² dividing C

The nonzero types form a pentagon with edge weights 8, and the zero star has five weight-4 edges. Total nonzero-cone unordered weight is 60. Choose the nonzero signs to cross four pentagon edges. Their sum is +1 or −1; after simultaneous reversal take +1. The cube objective reduces to
```
−(2/5)(1−ρ) + ((1−ρ)/15) m_0 + ρ m_0².
```
This nonzero sign pattern is optimal even allowing a fractional zero type. A pattern crossing two pentagon edges has cycle contribution (2/15)(1−ρ) and star contribution no smaller than −(1/5)(1−ρ), so cannot beat the displayed pattern even at m_0=0. A pattern crossing no pentagon edges is worse still.

When 11²|C, the local root-factor relation gives ρ=S_(C/121)/(12+S_(C/121))≥1/13 since S_(C/121)≥1. Thus the minimum occurs strictly inside the zero interval at
```
m_0 = −(1−ρ)/(30ρ).
```
The exact hybrid supremum is
```
1/2 + (1−ρ)/5 + (1−ρ)²/(1800ρ).
```
The residue-only optimum is (1−ρ)·11/15; the strict gain from allowing the zero bin to split is ρ/2 times (1−(1−ρ)/(30ρ))². In contrast at valuation one the optimum is exactly 11/15 even among all fixed hybrid cuts. The extra capacity is therefore localized to the one retained jointly-zero coordinate, rather than to all residue pairs.
