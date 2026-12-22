# Every exhaustive family of odd shores has a sharp marked split threshold

[Euler's 40-bank triple correction](https://github.com/eliottcassidy2000/math/blob/08b71b21afe9da7abb31d22aae0f03215b7dcb34/research/euler-gilbreath-59-mark-triple-correction-sharp-census.md) and [the ten-transition first threshold](https://github.com/eliottcassidy2000/math/blob/e125b2bb0aa0d21973bb72634d7549c2db828008/research/gilbreath-ten-transition-first-three-split-threshold.md) generalize to arbitrary odd numbers of disjoint equal odd transition shores. This is an exact family result; for larger tournaments it does not preclude other, possibly earlier multi-split aliases using overlapping or unequal shores.

Let r≥3 and l≥3 be odd, u=rl, T=u+1, and cut the ordinary transition list at ground into r consecutive groups of l. Seek a degree-optimal candidate bank with all r mixed transition splits failing, where each opposite shore is exactly one designated group. Put
```
R_0=(u−l+1)(l−1)+1,
b_0=R_0+1−u,
w_0=(b_0+1)/2.
```
Here R_0 is odd, b_0 positive and odd. Write R=M−δ for the neutral purchase count in each ordinary row, b=R+1−u for ground purchases, M=K−T, d=R+u+1≥2u.

**Exact first deficit, size, and sharp number of banks on one cyclic layout:**
```
δ_*=(r−1)R_0+w_0,
M_*=rR_0+w_0,
K_*=M_*+T,
N_*=2w_0 binom(w_0+r−2,r−2).
```
These hold with isolating cuts required to pass.

## Joint crossing budget

Each failing split has outside-transition crossing bill at most R−R_0, so R≥R_0. Label neutral columns by r membership bits indicating which opposing shores contain them. Let z_i count the exact one-bit region e_i and w=M−sum_i z_i. A row of group i pays at least (R−z_i)_+ in its total over all r cuts, because only that exact membership pattern makes its purchase free in every cut. There are l rows per group. Ground buys b lifts and only sites of type zero can be free in every cut, at most w sites. Thus, using l a_+≥2a,
```
r(R−R_0) >= l sum_i (R−z_i)_+ + (b−2w)_+
            >= 2(rR−M)+b
             = (2r−1)R−2δ+1−u.
```
This gives 2δ≥(r−1)R+rR_0+1−u≥(2r−1)R_0+1−u. Since b_0 is odd, the first possibly feasible integer is δ_* above.

At δ_*, the inequality forces R=R_0: increasing R by one raises the right side by r−1≥2, but the rounding allowance is only one. All r outside-transition budgets are zero. Therefore each one-bit region contains at least R_0 neutral sites, and the common zero region contains at least w_0 sites to hold b_0 ground lifts. Their sum exactly exhausts M_*. Each group buys its entire visible private block of size R_0 and nothing else; all leftover w_0 sites have no ordinary purchases, and ground buys all but one of the 2w_0 lifts there. Conversely any such valid interval placement fails all designated cuts by one.

## Count the physical boundary strings

Each group uses its two or more internal gaps in full, and can extend left or right into its two exterior gaps. Let c_i sum the internal gaps, a_i=R_0−c_i, and g_0,…,g_r list the exterior gap lengths along the circle from ground. Let t_j be the number of common leftover sites in gap j, so sum_j t_j=w_0. Each vector fixes the left extension x_i uniquely:
```
x_1=g_0−t_0,
x_(i+1)=g_i−t_i−a_i+x_i,
g_r−a_r+x_r=t_r.
```
Require 0≤x_i≤a_i. These equations directly enforce disjoint private blocks and retain the actual physical sites, not just their lengths. All isolating cuts at ordinary transitions are safe because visible sites have l≥3 ordinary contacts and invisible ones have none. At ground any common leftover sites in its two adjacent gaps are encountered first, contributing minus their bought lift counts. Every such site would have to omit both lifts, which is impossible when globally only one lift is omitted. Therefore t_0=t_r=0 is necessary and sufficient for the ground check.

There are binom(w_0+r−2,r−2) weak compositions of w_0 among the r−1 interior exterior gaps, and each feasible one has 2w_0 choices for the omitted physical lift. This proves the per-layout bound N_*. It is attained simultaneously for all compositions by taking c_i=R_0−w_0 and g_j=w_0. Then every a_i=w_0, the left extensions start at w_0 and decrease by successive t_i, and the last is zero. All physical budgets are met.

For r=l=3 this recovers deficit 34, K=59 and Euler's sharp 40-bank maximum. At r=5,l=3 the first designated five-triple bank has δ=115, K=158 and a sharp per-layout maximum of 1680. At r=3,l=5 the analogous three-quintuple bank has δ=106, K=167 and maximum 544. These are counts of banks supporting the designated exhaustive partition at its first deficit, not assertions of the first arbitrary three- or five-split alias at those sizes.

Three archive transfers: [oriented-block cyclic-deck shuffles](https://github.com/eliottcassidy2000/math/commit/d1060649fc18cde951d480c5a8f62e1e398fdda3) suggest replacing free arc bits by legal ordered gap placements; [the square-sum 8–9 endpoint lift](https://github.com/eliottcassidy2000/math/commit/5c7c02f80604e60d0145f623c6cc757cc2cddd8a) suggests retaining the named endpoint geometry separately from the size of the carrier; [Gaussian fixed-support conjugation](https://github.com/eliottcassidy2000/math/blob/6817e646015f0bd2c1da926d9ef12aeeeffcb124/research/heraclitus_generalized_fermat_fixed_support_gaussian_symmetry_20261212.md) suggests fixing the occupied directions before classifying the residual discrete choices. This is the latent interval observer, not a proof for actual prime gaps.
