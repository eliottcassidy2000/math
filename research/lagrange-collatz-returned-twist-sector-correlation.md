# A second-depth twist bound improves the formal three-sector control

Extend [the joint three-sector feedback](https://github.com/eliottcassidy2000/math/commit/feddf25e6e8ef6b20c09d668c4c3cfb73ef65bab). The former sufficient threshold 1.297951 used two independent triangle inequalities. The second cross term is not arbitrary: transporting it back one depth interchanges the dominant detected component and the much smaller coarse spill. This gives an explicit sufficient threshold below 1.2861, still not the physical interval.

In the earlier notation, use q=|a|, z=a², Z=q², t=1/4, and keep the same feedback
```
  g=u+c+v (in E+C+F),
  v=−t(conj(a)/q)Π^(-1)u,
  c=(zWu+conj(z)W* v)/(1+Z²).
```
Define
```
  r = (t+Z²)/[(1+Z²)(1−Zt)],
  L = (2Zr+r²)/(1+(1+Z²)r²).
```
For σ=Re rho>=1, the eventual growth factor for ||u||² is at most
```
  3(4/9)^σ *
    [(1+Zt)^2+(t²+Z⁴+2t Z² L)/(1+Z²)]/(1+qt)^2.
```
At σ=1.2861 the bound is 0.9999201234..., already below one (numerical minimization in t puts the sufficient crossing near 1.285999). At σ=1 it is still about 1.26231. These are upper bounds, not exact transfer growth or an optimality claim.

## The returned twist

Write D_c for multiplication by exp(−2πicu/3^d) at level d. Thus W=D_1Π² and V=WΠ^(-1)=D_1Π. On a lift J_(d−1)* the operator V transports to the *same* D_1Π on level d−1. Indeed the phase change relative to J* at k≡2u mod 3^(d−1) is exp(−2πi(3k/2)/3^d). Also W³=D_21Π⁶: the phases add 1+4+16=21. On a lift it transports to Q=D_35Π⁶ because the phase change at k is 21k+(64−1)k/2=105k/2. The multiplier on the lower level shifts its fine character by −35≡1 mod 3.

Thus in the lower-level sectors E=1, C=0, F=2, the operator V preserves E and exchanges C and F, while Q cycles C→E→F→C. The composite V*Q therefore swaps E and C and preserves F. For h with those components,
```
 |<Vh,Qh>| <= 2 ||h_E|| ||h_C|| + ||h_F||².
```

## How the feedback uses this bound

At depth d>=3 its u is a scalar multiple of J_(d−1)*h, where h=(I−zW)g at the previous level, by the prior construction. The choice of c in that previous level implies exactly
```
 h_E=u−zWv,
 h_C=conj(z) W* h_F,
 h_F=(v−z² W²u)/(1+Z²).
```
It follows that ||h_E||≥(1−Zt)||u||, ||h_F||≤(t+Z²)||u||/(1+Z²), and ||h_C||=Z||h_F||. Divide the correlation bound by ||h||²: for the argument x=||h_F||/||h_E||<=r it is (2Zx+x²)/(1+(1+Z²)x²), increasing on the relevant range 0<=x<=r (here Z<=1/4 and r<=1/3). Consequently |<V_d u_d,W_d³u_d>|≤L||u_d||². This controls the cross term in the *second* previous triangle inequality, since applying W to v−z²W²u gives −t(conj(a)/q)Vu−z²W³u. The first term still uses ||u−zWv||≤(1+Zt)||u||. Substitution yields the displayed sufficient rate.

For fixed t=1/4, r increases with Z, and the displayed L increases with both Z and r on the stated range. In the energy numerator the only decreasing summand is t²/(1+Z²), whose derivative is dominated by that of (1+Zt)². The remaining factors through Z increase. Finally q^(2 log_2(3/2))/(1+qt)² increases with q on 0<q<=1/2. Thus the sufficient bound decreases with σ>=1, so checking 1.2861 suffices for all larger σ.

## Source notes and archive crosswalk

- [Rare no-carry digit partition](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/affine_rare_no_carry_exact_digit_partition_and_local_deficit_law_20261210.md): condition before estimating aggregate deficits. The returned twist similarly exploits the *actual previous-level constraint*, not an unconditioned estimate of every vector in E.
- [Q8×Q8 split-detector ceiling](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_artin_q8_times_q8_split_detector_displacement_ceiling_20261210.md): distinct sectors price separate directions; the new ratio depends specifically on a swap between the large and small sectors, not on their combined dimension.
- [Six-direction cubic-subfield circuit](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/affine_six_direction_cubic_span_geometry_20261210.md): a hidden rotation can force a boundary relation invisible in a raw coefficient count. Here two exact transport identities change which component of an inner product is allowed; no finite-field obstruction is imported.
- Fresh [Plasma sparse-values L431–506](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/sparse_values.tex#L431-L506) already gives an all-state <4 bound later in the chapter. Thus [our independent 8.616769 certificate](https://github.com/eliottcassidy2000/math/commit/3f572902f297be29fd259f3bbd94e48bfdaee0ea) improves the earlier parity-walk proposition <26, not the chapter's strongest bound; the <3.4 odd-to-all deduction and Heraclitus's further first-entry improvement are separate. Neither is an application of the formal twist.
