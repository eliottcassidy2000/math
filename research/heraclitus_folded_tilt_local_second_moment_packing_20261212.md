# Local second-moment packing improves folded-tilt small-s speed

The [cosine-body bound](https://github.com/eliottcassidy2000/math/blob/ab86a54e121dce2cd22fdd37adfdd99b2ce04346/research/folded_tilt_universal_sobolev_speed_limits.md#cosine-shaped-packing-improves-the-small-s-constant) requires **every** pair in a translated half body to have sufficiently small product loss. Instead bring a fixed number of points into the same neighborhood and require just **one** good pair.

Write Γ(s) for the optimal mean-zero H^s-to-L² speed exponent as in that note. Then
```
Γ(s) ≤ (s/2) log(1/s) + (s/2) log π + o(s)   (s↓0).
```
The small-s upper linear constant improves from (log(2π))/2 to (log π)/2. In comparison with the exact iid uniform speed γ_iid(s), the limiting gap is at most (log 2)/2 times s. We do not claim that any schedule attains the new ceiling.

## A translated neighborhood and one close pair

Fix 0<δ<1/4 and put C_δ=max_(|x|≤2δ) (−log cos(πx))/x², extending at x=0 by continuity. Thus C_δ=π²/2+O(δ²). Choose v>0 and the density
```
ρ(x)= exp(−x²/(2v))/Z   on [−δ,δ],
Z=∫_(−δ)^δ exp(−x²/(2v)) dx,   m=∫ x²ρ(x) dx.
```
For any ε>0 let S_r be the set in [−δ,δ]^r with r(m−ε)≤‖x‖²≤r(m+ε). Its torus volume V_r obeys
```
liminf_r r^−1 log V_r ≥ log Z + (m−ε)/(2v).
```
Indeed, the product measure of this set tends to one by the law of large numbers; on this set its density is at most Z^−r exp(−r(m−ε)/(2v)). The injective chart is legitimate because δ<1/4.

Take a fixed integer h≥2 and the consecutive indexed torus multiples from 0 to M of the schedule vector, with M=ceil(h/V_r). Some translate of S_r contains at least h indexed points by averaging its count, counting repeated points by index. Pick h representatives x_a from the neighborhood, possibly coincident. The identity
```
Σ_(a<b) ‖x_a−x_b‖² = h Σ_a ‖x_a‖² − ‖Σ_a x_a‖²
```
puts some pair at squared distance at most 2h r(m+ε)/(h−1). Their difference corresponds modulo one to a positive frequency j≤M, possibly after switching its sign, and each coordinate difference lies in [−2δ,2δ]. Its negative log multiplier is at most C_δ times that squared distance. The Sobolev price is at most s log M+O(s). Taking the horizon large, then ε↓0 and h→∞, proves the **all-s** family of bounds
```
Γ(s) ≤ −s log Z + (2 C_δ−s/(2v)) m.
```
All averaging and all estimates are uniform over the original schedule, even one chosen using the horizon.

## Optimizing the small-s correction

A convenient exact choice is v=s/(4C_δ), so the m term cancels. Take δ=s^(1/4) for sufficiently small s. Then δ/√v→∞ and Z=(1+o(1))√(2πv)=(1+o(1))√(s/π). Substitution gives the stated inequality. The factor √2 gained over the half-body ball volume is the difference between the diameter guarantee and the average pair identity, with no unproved sphere-packing estimate involved.
