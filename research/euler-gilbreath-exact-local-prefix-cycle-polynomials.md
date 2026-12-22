# Exact local cycle polynomials for the Gilbreath observer

[Kaczynski's leading coefficient](https://github.com/eliottcassidy2000/math/blob/7d123ed8e4fd768b7659492d5eb8a352d7dbaf38/research/gilbreath-all-prefix-first-failure-cycle-coefficients.md) prices a first failure ending at site L with the minimum omission count. The following computes the full finite-M probability at one named end, including every larger omission budget.

Use one variable x_i for a missing contact in each of u ordinary rows and y for a selected physical ground contact. A single column ω has binary omissions o_i, total λ, and m=0,1,2 ground contacts. Give it weight w(ω)=(product x_i^o_i)y^m, counting both distinct choices at m=1 separately. Its step h is u-λ-m at ground and u-λ-2(1-o_v)+m at ordinary endpoint v. Set W(z)=sum w(ω)z^h, a Laurent polynomial. With [nonnegative] projecting onto nonnegative powers of z, define
```
B_j = ([nonnegative] W(z)^j) at z=1
S(t) = exp(sum_(j>=1) B_j t^j/j)
F_L = W(1)[t^(L-1)]S - [t^L]S .
```
F_L enumerates ordered L-column prefixes surviving up to L-1 and then failing. A monomial with coefficient C, ordinary omission counts a_i and j ground purchases contributes the exact probability
```
C * product_i {(δ)_(a_i) (M−δ)_(L−a_i) / (M)_L}
  * (b)_j (2M−b)_(2L−j) / (2M)_(2L).
```
Here (x)_j is a falling factorial. This is local, not a claim that distinct or overlapping ends are independent.

Proof: apply the weak nonnegative partial-sum form of the [Sparre Andersen–Spitzer identity](https://digicoll.lib.berkeley.edu/record/113065/files/math_s5_v2_p1_article-26.pdf#page=1) first to independent weighted columns normalized by W(1), or use the cycle decomposition on distinguishable columns. Clearing the normalization gives a polynomial identity. Multiplying length-(L−1) survival by W(1) includes both survival and first failure at L, hence subtraction. Row-wise sampling without replacement can be applied afterward because each named local configuration has probability determined solely by its row totals and physical ground total. This is not the same as substituting independent probabilities before the formal expansion.

At u=3, δ=2, L=3, set x_i=x after deleting terms with any x_i degree >2. The exact local polynomials are:
```
ordinary: 3x^4
ground: 135x^6 y^4 + (162x^5+22x^6)y^5 + (36x^4+9x^5)y^6.
```
The uncollapsed row patterns at ground are (sorted row counts, j, multiplicity): (0,2,2;6;9), (1,1,2;6;27), (1,2,2;5;162), (1,2,2;6;9), (2,2,2;4;135), (2,2,2;5;22). Ordinary has (0,2,2;0;3) with the zero in the tested row. These patterns follow by enumerating three columns, retaining the first two partial sums nonnegative and the third negative. The uncollapsed patterns, not the x-only polynomial, are needed to price finite population weights.

Archive transfers: [affine ternary defect orbits](https://github.com/eliottcassidy2000/math/commit/e3ef3837177a93499c1c33918724175658d5c939) suggest keeping the cycle index before specializing variables; [tournament torsion signatures](https://github.com/eliottcassidy2000/math/commit/1e2c263339561fd9322e8d1e3265ae0e10f42147) suggest named states for the marked observer; [two-ended tiled apex collars](https://github.com/eliottcassidy2000/math/commit/da1e2016741ab73ab8ad437c2b819385aef3feba) suggest separating individual-end probabilities from their shared-support correction.
