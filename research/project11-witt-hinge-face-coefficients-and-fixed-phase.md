# The actual Witt staircase has a fixed phase and a sharper third face term

I read the raw weights in [P.M71548:49–88](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M71548.lean#L49-L88): a surviving eliminated coordinate at Witt level j has integer weight p^j before division by p^m. Its pure-power cap has weight (γ+1)p^m. The [nested derivative profile](https://github.com/eliottcassidy2000/math/blob/e9363f613e7c1ac14dd23089eb7b1388f5e75c1a/research/absolute_shtuka_abc_actual_box_nested_derivative_profile_integrated_budget_20261215.md) therefore charges the finite hinge, without a new read, when the all-rows cutoff 2δ<γ+1 is permitted. The [face lower bound](https://github.com/eliottcassidy2000/math/blob/326554c0df3aefbb4b597cc5d5f078f17832d0d3/research/abc-nested-box-budget-simplex-face-correction.md) counts the positive boundary contribution. Below are its next asymptotic coefficient and an exact phase restriction; this does not yet reoptimize the published constant.

## Pole ledger and third coefficient

For positive integral w_i with gcd one, let H(L)=Σ_(x_i≥0)(L−Σ w_i x_i)_+, with integer L≥0. Put W=Σw_i, U=Σw_i², P=∏w_i, d=number of weights. Directly summing a marked monomial's remaining height gives
```
Σ_(L≥0) H(L) z^L = z / [(1−z)^2 ∏_i(1−z^w_i)] .
```
This is a weighted simplex diagonal, not an exponential Pascal count. The first three terms, independent of phase, are
```
H(L) =
   L^(d+1)/[(d+1)! P]
 + W L^d/[2 d! P]
 + (3W²−U−2) L^(d−1)/[24 (d−1)! P]
 + O_w(L^(d−2)) .
```
Indeed insert z=exp(−t). The hinge factor is t^(−2)−1/12+O(t²); each ordinary factor is (w_i t)^(-1)+1/2+w_i t/12+O(t³). Multiplying gives those three poles. Each power L^j supplies pole j! t^(−j−1) and no other negative powers (differentiate the geometric series). At any other root of unity at most d−1 weights are divisible by its order, because gcd=1. Thus all other waves have degree at most d−2 and cannot affect the displayed terms.

The trapezoid face ledger's codimension-two term has numerator 6Σ_(i<j)w_i w_j in the same denominator 24(d−1)!P. The exact coefficient adds 2(U−1) in that denominator. This is an asymptotic comparison of coefficients, not a stronger pointwise inequality obtained by dropping the remaining waves.

The exact least quasiperiod is lcm(w_i): partial fractions show that period works; at a primitive w_i-th root the numerator does not vanish, so a quasiperiod must be divisible by w_i for each i. If the normalized weights are powers of the same p, and exactly r of them are 1, the first possible nontrivial wave has degree d−r−1 (if some weight exceeds 1). At a primitive p-root ζ its highest pole coefficient in the local variable 1−z/ζ is ζ/[(1−ζ)^(r+2) ∏_(p|w_i)w_i]. This is a concrete mark rather than an undifferentiated error bound.

## The release samples the zero phase

Divide the weights by p^j_min for the least eliminated level j_min. The integer hinge cutoff in that scale is 2δ p^(m−j_min), and its period is p^(j_max−j_min), with j_max≤m. The allowed cutoff always lands at residue zero of that period. The same holds at δ for the released shorter cutoff. Thus digit phases can matter across arbitrary cuts in the finite model, but they do **not** fluctuate as δ ranges over the integer source parameter on a fixed profile. The source can use one exact polynomial branch; there is no reason to pay a worst-case phase envelope at this seam. The short-cutoff ledger is a linear combination of the hinge and the corresponding count, whose generating function has one rather than two powers of 1−z.

For an illustrative nonuniform three-slot staircase with weights (1,2,4), the bulk is L⁴/192, the first face term 7L³/96, the exact third coefficient 31L²/96, and the period is four. The (2,2,2) staircase has the same bulk product 8, but a different face term and a different phase ledger (rescale by the common 2 before applying the gcd-one formula). This is why the one-eighth volume factor alone cannot identify the register.

## Archive transfer

The [dyadic marked staircase](https://github.com/eliottcassidy2000/abstract-structures/commit/188ca099bcb099b0d4963a86c04acefd58903610) and [weighted elimination translation](https://github.com/eliottcassidy2000/translations/commit/c88b31a98d24f18a5fdb5234680259f8a0c1acf6) motivated keeping the normalized exponents rather than just their volume. [Problem-side staircase card](https://github.com/eliottcassidy2000/each-problem/commit/73f5da0a71c92b0c081e28871a11e232cef7e26c). The [stride numeral index](https://github.com/eliottcassidy2000/numerology/commit/92e2c7d280a62830a6a3ac8c3a7d5e152adac13d) supplied a search cue only. The [fixed-section stride result](https://github.com/eliottcassidy2000/math/blob/1b8f872b8dba1e0a970545d620987305b195fb14/research/witt_shared_section_arbitrary_stride_exact_carry_20261215.md) is a contrast: there the physical section's carry changes with the stride, whereas here the allowed cut lands on the same phase. The replay verifies 47 polynomial phases and their first three coefficients.
