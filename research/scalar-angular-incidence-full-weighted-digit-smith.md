# Full angular Smith factors at arbitrary abelian p-power depth

Let B=∏ C_(p^a_i), p odd, and X_(ω^j) be the [angular incidence block](https://github.com/eliottcassidy2000/math/blob/06d52dfa179ee88eeaedc5f9772c3f83eaba4ae7/research/scalar-shared-prime-defect-radial-angular-splitting.md), 1≤j≤p−2. For each coordinate choose digits d_(i,l) in [0,p−1], 0≤l<a_i, and retain the arrays with Σ d_(i,l)≡j mod (p−1). Each array contributes one Smith exponent
```
(Σ_(i,l) p^l [1+(a_i−1−l)(p−1)] d_(i,l) − j)/(p−1).
```
This fills the middle factors in the [reciprocal duality result](https://github.com/eliottcassidy2000/math/blob/877ea21d7eda40e68b046ec22bf1e75362fef343/research/scalar-angular-incidence-reciprocal-smith-duality.md), and reduces to its ordinary-degree rule for elementary centers.

## A Newton basis for the full Fourier lattice

Work over O=Z_p[ζ_(p^A)], A=max a_i, with uniformizer π. In a coordinate of depth a use ζ primitive of order p^a and replace ordinary Fourier columns by the evaluations of
```
N_b(T)=∏_(0≤l<b)(T−ζ^l),     0≤b<p^a.
```
This change is integral unimodular by monicity. Define w_a(b)=Σ_(h=1)^b p^v_p(h). For x≥b, the valuation of N_b(ζ^x) is p^(A−a) times the valuation weight of the length-b interval [x−b+1,x], which is at least w_a(b): there are at least floor(b/p^s) multiples of each p^s. At x=b equality holds, and if x<b the numerator is zero. Thus N_b(ζ^x)/N_b(ζ^b) is integral, and is unit lower triangular in the grid index. These columns are a target basis; the original Fourier image is diagonal there with π-exponents p^(A−a)w_a(b).

The reduction of that normalized column is exactly binom(x,b) mod p. If a higher multiplicity count is strict in the interval, both sides vanish: the extra count is exactly a positive contribution to v_p(binom(x,b)), by factorial valuations. Otherwise the multiplicity counts agree at every level, and the leading unit of ζ^x−ζ^l is a constant for that valuation times the p-free part of x−l mod p. All those constants cancel between numerator and denominator, so the ratio of the leading units is the ordinary binomial coefficient mod p. Lucas then gives ∏_l binom(x_l,b_l) on the digit grid. Finally
```
w_a(b)=b + Σ_(s=1)^(a−1) (p^s−p^(s−1)) floor(b/p^s)
      =Σ_(l=0)^(a−1) p^l[1+l(p−1)] b_l .
```
Consequently, with the *uniformizer weights included*, the digit costs are p^(A−a+l)[1+l(p−1)] in π-units.

## The marked angular projection

Tensor these Newton bases. The reduced Fourier filtration at threshold D consists exactly of digit polynomials with weighted degrees at most D, using the digit costs just displayed. Passing from digit binomial polynomials to ordinary monomials is triangular with respect to weighted degree. The Teichmüller dilation x→u x acts on the digit functions by a triangular substitution: digit l has leading term (u mod p)x_l plus a function of the lower digits. For Teichmüller dilation the latter may not have smaller weighted degree for all a. Therefore a safer argument is to diagonalize using trace on the filtration: the weighted filtration is stable because Fourier transform intertwines dilation. Substitution of a digit polynomial of lexicographic multi-degree b gives its original leading lexicographic monomial times u^(Σ b_l); every changed digit contributes a polynomial in strictly lower digits, and reducing powers x_s^p=x_s cannot raise the largest changed digit. The triangular statement is with higher digits ahead of lower digits, in each coordinate. Hence on each filtration space the diagonal character of a monomial is ω^(Σb_l). The character projectors are integral since p−1 is a unit. This counts the angular elementary divisors with precisely that residue class of digit sums.

The angular Fourier map differs from X_(ω^j) by the Gauss scalar of valuation p^(A−1)j. Passing from π-exponents to p-exponents divides by (p−1)p^(A−1). Thus the equivalent direct Smith formula in the **usual least-significant-first digits** is
```
 [Σ_i Σ_l p^(l+1−a_i)[1+l(p−1)] b_(i,l) − j]/(p−1).
```
This expression can be fractional if used without correcting the Newton weight, so it is **not** asserted. The valuation of ζ^x−ζ^l is p^(A−a+v_p(x−l)), but the primitive weighted orbit Fourier step removes a Gauss factor of valuation p^(A−1)j; hence a fractional result would contradict its integrality. The missing observation is that the earlier formula for w_a has the digit coefficient p^l[1+l(p−1)] only with the valuation increments p^s−p^(s−1): expanding yields p^l + l(p−1)p^(l−1), not p^l[1+l(p−1)]. Moreover the claimed weights must be congruent modulo (p−1)p^(A−1) on each angular orbit, which is not clear from the digit filtration alone. The full weighted formula at the head of this note should therefore not be used until this compatibility is repaired.
