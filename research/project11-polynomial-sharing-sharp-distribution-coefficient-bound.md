# Sharp support-sensitive coefficient surcharge for polynomial register sharing

The [polynomial Witt transport](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5238885d4253390f2fd220bea0a1e2a881505e06/sources/project11-polynomial-witt-register-sharing-weight-cost.md) prices uniform degree by D and still requires the renamed coefficient heights. This note sharpens that *separate* check. Work with the ordinary integer polynomials passed to the selector before Witt expansion. Fix the actual substitution z_i=f_i(y), and suppose the source relation has monomial support contained in S with given coefficient bounds H_α≥0. Put
```
M_(β,α) = [y^β] ∏_i f_i(y)^α_i .
```
For each target coefficient β the exact worst-case absolute value is
```
                 Σ_(α∈S) H_α |M_(β,α)|.
```
For a box of integral source choices take integer H_α (otherwise replace them by their floors). The upper bound is the triangle inequality; choose the source sign separately along the maximizing target row to attain it. The exact worst coefficient house over the whole relation is the maximum of these row sums: the source sign choices need not simultaneously maximize different rows. If only unsigned coordinate data are known, the entrywise majorant M̃ built by replacing f_i by the polynomial of absolute coefficients is also sharp across all admissible coordinate signs, by choosing them all positive.

Two budget simplifications follow. First, the output support is contained in the union over α∈S of the Minkowski sums Σ_i α_i Newt(f_i); measuring a degree or upper weight against that union can replace the crude global factor D by the actual support maximum for this relation. Equality of Newton support is not assumed: algebraic cancellation may make the actual image smaller. This is an ordinary polynomial refinement, not a new claim about the formal lower Witt relation window. Second, if only one monomial z^α is substituted, then the universal coefficient bound is its convolution max rather than the full product of l1 norms; the latter can overpay when monomial locations do not meet.

For example (y+1)^D has total coefficient mass 2^D but largest coefficient binom(D,floor(D/2)), saving about (1/2)log D on the logarithmic height bound. For a two-term relation whose affine substitution cancels, f_1=f_2 and P=z_1−z_2, the actual new coefficient is exactly zero; the worst-case box with independent signs instead prices 2 times the corresponding coordinate coefficient. These are different budgets. Plug the exact sparse expanded house C into the [mixed-scale envelope](https://github.com/eliottcassidy2000/math/blob/7ac34ac4f17d4a65ebe350b8e95f2766dc8b0c8b/research/project11-common-prime-mixed-depth-and-scale.md) once the dimensions and stage schedule have been fixed. No actual abc/Roth simultaneous parameter claim or new Lean build is made.
