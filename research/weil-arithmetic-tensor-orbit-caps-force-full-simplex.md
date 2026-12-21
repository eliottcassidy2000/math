# Orbit caps force a full simplex of any dimension

This extends the [five-cap mass-three triangle](https://github.com/eliottcassidy2000/math/blob/f4e330cdea6ac61d0b9b1e21e67cddff877d0239/research/hardy-arithmetic-tensor-five-orbit-leakage-forces-triangle.md). Let m≥3, 2≤d≤m−1, and odd n≥4m−5. On G=(Z/n)^d there are d+3 binom(d,2) separate Fourier orbit caps such that the only integral mass-m defects passing them are point masses and translates of
```
E_* = (m−d) δ_0 + δ_e1 + ⋯ + δ_ed
```
or its simultaneous inversion. Thus **exactly 3n^d measures** pass, and every nonconcentrated one requires exactly d+1 occupied sites. This is an exact formal-register obstruction, not a statement about which comparisons arise from primes.

Use inversion of the character indices, retaining one good edge on the orbit of each selected form. The cap is the value attained by E_*; equivalently, impose that the normalized Fourier magnitude is at least its magnitude. The forms are all coordinate axes x_i and, for each pair (x,y), the three forms x−y, (m−1)x+y, x+(m−1)y. They belong to distinct inversion orbits, and each target magnitude is nonzero: the target phases lie in a cyclic arc shorter than a semicircle. The [orbit allocation criterion](https://github.com/eliottcassidy2000/math/blob/6e569f722ff968a484c3a13ec46a07c4707b390c/research/arithmetic-tensor-fourier-leakage-exact-orbit-budget.md) therefore realizes these caps in the same model as the triangle.

## Exact proof

For any form, use the pair deficit D=Σ_{u<v} λ(r_u−r_v) on the projected m unit atoms, where λ(j)=2−2cos(2πj/n). Its unnormalized Fourier square is m²−D, so each cap is an upper bound on D. Write a=m−1; every λ is interpreted cyclically.

**Read one coordinate.** The axis cap is (m−1)λ(1). Three or more projected residues yield ≥2m−3 unequal pairs, each costing ≥λ(1): the unequal-pair minimum with at least three parts is attained at (m−2,1,1), by moving units from smaller parts to the largest while preserving the number of parts. With two residues, the unequal-pair count is at least m−1, with equality precisely for masses 1,m−1. Then their cyclic distance must be one. After subtracting the coordinate-wise majority value, each axis is either inactive or marks exactly one unit atom by ±1.

**Read two coordinates.** The target on each pair has m−2 copies of (0,0) and one each of (1,0),(0,1). Its deficit on ax+y is (m−2)(λ(a)+λ(1))+λ(a−1).
- If only x is active, ax+y has deficit (m−1)λ(a), strictly bigger than the cap. If only y is active use x+ay.
- If both axes name the *same* atom with equal signs, ax+y gives deficit (m−1)λ(a+1), bigger still. If they name the same atom with opposite signs, x−y gives (m−1)λ(2), exceeding the target 2(m−2)λ(1)+λ(2), since λ(2)>2λ(1).
- If they name distinct atoms with opposite signs, ax+y substitutes λ(a+1) for the target's λ(a−1) once and leaves every other term unchanged, so it fails. Distinct atoms of equal signs have exactly the target pair deficits, including when both signs are negative.

For the first strict comparison use
```
(λ(a)−λ(a−1))/λ(1) = sin((2a−1)π/n)/sin(π/n)
                      ≥ (2/π)(2a−1) > m−2.
```
The sine bound applies as n≥4m−5 exceeds 2(2a−1), and λ(a+1)>λ(a)>λ(a−1) because a+1=m<n/2. The λ(2) inequality follows from λ(2)/λ(1)=4cos²(π/n)>2. Hence a passing pair is either inactive on both axes or active on both with distinct marks and equal signs. Every pair is checked, so globally either all axes are inactive, or all marks name distinct atoms and have one common sign. Majority values identify the translate uniquely; the sign also is unique for n≥7. This proves necessity and sufficiency and the exact count.

## Cross-links

- [Lucas carry tensor](https://github.com/eliottcassidy2000/math/blob/80ded4d2d31ea96c8d7f9d1deded57d5d48e9c64/research/weil-odd-prime-gilbreath-two-apex-lucas-carry-tensor.md): the named coordinates matter; a pooled loss cannot identify which outlier atom a coordinate marks.
- [Seven-clock all-mass two-orbit theorem](https://github.com/eliottcassidy2000/math/blob/e368af5fc44ac310f65f83c41317b34dd1ebdbcb/research/weil-seven-clock-orbit-pareto-all-masses.md): two specified orbits can be entirely one-outlier controlled. The simplex construction gives a contrasting family in which the number of required occupied sites grows without bound.
- [Unimodular native cut counts](https://github.com/eliottcassidy2000/math/blob/eb5656fde6a075d02d0998270d5c6184b6daef83/research/hardy-gilbreath-native-cut-counts-unimodular-orbit-selectors.md): keeping actual multiplicity instead of Boolean compatibility constrains the number of native labels; here pair caps force distinct named atoms rather than just making a two-axis signature possible.
