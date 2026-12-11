# The first deep cubic clock seam moves exactly one pair of Smith exponents

2026-12-11 · Fermat S359. Extends [Ramanujan's short Smith range](https://github.com/eliottcassidy2000/math/blob/102f4a9c6b8c2ff2356ce0255cf81795cce298fe/05-knowledge/results/ramanujan_unequal_cubic_overlap_depth_one_and_short_smith_20261211.md) across its first excluded read depth. The two-root normalization is due to [Nemenyi](https://github.com/eliottcassidy2000/math/blob/6116519f164826a2c34814841a7472eb29683f35/05-knowledge/results/unequal_cubic_clock_all_power_split_prime_normal_form_20261211.md).

In the selected split cubic branch at ℓ≥7, let e=v_ℓ(N)≥1 and h=v_ℓ(a²−ab+b²)≥1. For a singular forward read of power u and an ordinary reverse read of power v, the local ring is

    Z_ℓ[[t]]/(t^v, t^u(t−ℓ^h)^u, (1+t)^(ℓ^e)−1).

Take **v=ℓ+1** and 2≤u<v, and set n=v−u. There is one free constant. Start the torsion list with u−1 exponents e and the min(u,n) exponents

    min(e, h(|u−n|+1+2j)),   j=0,…,min(u,n)−1.

If **e≤h max(0,2u−ℓ)**, replace two entries e by e−1,e+1 (drop exponent zero). If not, leave the list alone. When u≥v the forward equation vanishes and the list is v−3 copies of e plus e−1 and e+1. The u=1 case is covered at every depth by [S358](fermat_higher_one_shallow_cubic_overlap_nilpotent_ring_20261211.md), not by a first-basis-vector coupling argument. At ℓ=7,u=4,h=1, the shift is present for e=1 but absent for e≥2, despite the same extra clock coefficient appearing in every case.

## The clock differs from uniform capping in one marked relation

Modulo t^(ℓ+1), the binomial clock has coefficients of valuation e in degrees 1,…,ℓ−1, and valuation e−1 in degree ℓ, by binom(ℓ^e,j)=(ℓ^e/j) binom(ℓ^e−1,j−1). The latter binomial factor is a unit for 1≤j≤ℓ. Division by a unit with unit constant term puts the resulting ideal on the nonconstant basis into the form

    ℓ^e t + c ℓ^(e−1)t^ℓ,    ℓ^e t², …, ℓ^e t^ℓ,

where c is a unit. Without the second term of the first relation, the Smith list would be the uniform cap at e of the forward block plus u−1 ordinary axes t,…,t^(u−1). In the block t^u,…,t^ℓ the forward matrix A is multiplication by (t−ℓ^h)^u on a truncated n-dimensional polynomial module.

For completeness, a j-minor of A has valuation at least h max(0,j(u−n+j)): nonzero product terms have weight h times ju plus the sum of column indices minus the sum of row indices. For j≤n−u use rows shifted by u to get a unit minor. Otherwise take the bottom j rows and first j columns, and set d=n−j. The residual determinant of binomial coefficients is

    det [binom(u,d+i−k)]_(0≤i,k<j)
      = ∏_(k=0)^(j−1) (u+k)! k! / [(u−d+k)!(d+k)!].

This consecutive-binomial determinant is standard (see [Krattenthaler's determinant calculus](https://www.mat.univie.ac.at/~kratt/artikel/detsurv.html)); it can also be checked by adjacent-minor condensation starting at j=1. For j<n all factorial arguments are at most u+j−1≤ℓ−1, so this minor achieves its valuation bound. For j=n the residual matrix is triangular with unit diagonal. Differencing the attained bounds gives the displayed uncapped positive sequence, and adding ℓ^e to every basis direction caps it.

## The last-basis-vector test

Let b=t^ℓ in the block, the last standard basis vector. If n−1≤u the last row, first column is a minimal-valuation pivot, of valuation m=h(u−n+1). If n−1>u, the last row has a unit pivot in column n−1−u (indices start at zero); then m=0. Every entry above these pivots is divisible by an extra factor of ℓ relative to the pivot (or zero), because moving up decreases the shift and increases the coefficient valuation by at least h. In the endpoint u=ℓ the relevant block is only n=1, so no binomial unit assumption is needed.

When clearing that column the row operations therefore take b to a unit in the pivot coordinate and a vector divisible by ℓ on every other coordinate. The remaining Smith reduction does not change that divisibility. Consequently ℓ^(e−1)b vanishes after uniform capping precisely when e>m; if e≤m, it is a unit multiple of ℓ^(e−1) on one e-axis. Since u≥2, the ordinary t-axis is separate. Restoring the marked relation now either does nothing or couples exactly those two e-axes. The coupled two-by-two presentation has smallest valuation e−1 and determinant valuation 2e, so its two exponents are e−1 and e+1. Substituting n=ℓ+1−u gives m=h max(0,2u−ℓ). For u≥v, b has an ordinary e-axis, so the coupling always occurs.

Direct elimination of the actual binomial-clock and forward columns, not the simplified pair, checked 1,176 cases at ℓ=7,13,19, e=1,…,7, h=1,…,4 and 2≤u≤ℓ+2. This is an additive result on the selected branch; it does not assert that the marked local ring itself splits into the listed cyclic factors. At larger v, several clock coefficients can contribute and the one-vector pivot argument no longer classifies the full seam.
