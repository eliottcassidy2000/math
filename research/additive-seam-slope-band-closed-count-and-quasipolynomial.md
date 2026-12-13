# Closed endpoint and counting formulas for the additive seam slope bands

Use the [gapless edit-band theorem](https://github.com/eliottcassidy2000/math/blob/75da3a4b5ae3e88f011ad6bda75dd58e3b15af2b/research/additive_seam_mixed_edit_bands_exact_20261213.md) and the [three marginal profiles](https://github.com/eliottcassidy2000/math/blob/e636567d7fffc390a8878c27b533127c19ebc729/research/additive_seam_complete_mixed_edit_bands_20261213.md). For a slope w in units q/8, write b=w mod 3 in {0,1,2}, a=(w−4b)/3. If a<0 the band is absent. Otherwise offsets from the center M₀+wq/8 are all even integers from −2S to 2 binom(a,2), for sufficiently large rank at fixed w.

**Closed evaluation.** Let D(h) be the sum of binom(x,2) over a balanced partition of h into eight parts, and h_+=max(h,0). Then
```
S = binom(a,2) + B_b(a) − D((a−4b)_+),
B_0(a)=0,
B_1(a)=min(a,4),
B_2(a)=2a+1 if a<=2; 6 if a=3; 4+min(a,8) if a>=4.
```
For two annihilator edits the optimal type switches exactly once: crossing is better for a<=2, coincident ties it at a=3, and coincident is better thereafter. Complementary never beats crossing.

**Why.** The marginal lists for coincident halves begin with four 2s and four 1s; crossing begins with two 2s and six 1s, but gets the extra one forced saving; complementary begins with eight 1s and also gets the extra one. All three then have the same tail: eight 0s, eight −1s, eight −2s, and so forth. The first two prefix sums differ by zero through a=2 after removing the crossing bonus, one at a=3, and two thereafter. The one-annihilator case has four 1s before the same tail. Summing the tail gives −D, proving the formula without a search.

## Number of distinct totals

The band contains 2 binom(a,2)+B_b(a)−D((a−4b)_+)+1 distinct totals, not a count of named masks. In the mature range a>=4b, let rho be the least residue of 3w modulo 8. Since a−4b is congruent to 3w modulo 8,
```
# totals =
  5 w²/48 − (4b+1)w/6 + 2b²+2b/3+1 − rho(8−rho)/16.
```
Indeed D(h)=h²/16−h/2+rho(8−rho)/16 for h congruent to rho. This is an eventual period-24 quadratic quasipolynomial: the slope-dependent linear term sees mod 3, while the last term sees mod 8. In particular the number of distinct costs contributed by slopes 0 through W is
```
                 (5/144) W³ − (35/96) W² + O(W)
```
as W grows after taking rank large enough for the chosen window. For each fixed W the bands are disjoint at sufficiently large rank because their bounded offsets are dwarfed by q/8. This last asymptotic is an iterated window/rank statement, not a same-rank assertion at arbitrary growing W.

For example w=8 has offsets {−2,0}. The w=17 band (a=3,b=2) has offsets from −18 to 6 in steps of two, for 13 distinct costs. Both crossing and coincident placements attain its lower endpoint.
