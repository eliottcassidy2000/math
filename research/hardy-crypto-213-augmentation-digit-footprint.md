# Exact digit footprint of near-full additive-basis products

Cyclic 25/223 · 000213. Revisited [additive basis conjecture proof](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000213-additive-basis-conjecture-proof/tex/groups.tex), abstract, intro, idea, level selection, group ring and linear form/partial-pool consequences. This is a new session distinct from earlier cycle geometry: it gives sharp quantitative support after deleting factors from a full-length certificate.

Write q=p^e, G=(Z/q)^n, I the augmentation ideal of F_p[G], and L=n(q−1). With y_i=X^(basis_i)−1 the ring is F_p[y_i]/(y_i^q). For any 0≤j≤L, the coefficient functions of I^(L−j) are exactly the functions of the en base-p digits of g∈G represented by reduced polynomials of weighted degree ≤j, where the digit at height h has weight p^h. This is an exact weighted Reed–Muller dictionary, with canonical complement coordinates g→q−1−g.

Proof. Monomials y^(q−1−b), ∑_i b_i≤j, span the ideal power. In one coordinate,
```
[X^g](X−1)^(q−1−b) = (−1)^b binom(g+b,b)
                      = binom(q−1−g,b) mod p.
```
For the first equality expand (1−X)^(q−1−b)=(1−X^q)(1−X)^(-b−1) in formal series and retain degrees <q; the sign (−1)^b is correct also in characteristic two. The second follows from the generalized negative binomial identity and shifting the upper entry by q modulo p for b<q (multiply generating series by (1+z)^q=1+z^q). Lucas then expresses this as ∏_h binom(p−1−g_h,b_h). Each digit polynomial has degree b_h and nonzero leading coefficient because b_h<p. Their tensor products are triangular with respect to the weighted degree filtration, so their span is precisely the stated class.

**Exact minimum nonzero support.** Order the en digit weights increasingly, w=(1 repeated n, p repeated n,...,p^(e−1) repeated n). Starting with budget j, greedily take a_i=min(p−1,floor(remaining/w_i)) and subtract w_i a_i. Then the exact minimum over nonzero f∈I^(L−j) is
```
Π_i (p−a_i).
```
Proof: for a reduced nonzero polynomial on F_p^(en), repeatedly regard it as a univariate polynomial in a variable with leading nonzero coefficient polynomial in the others. Induction using the univariate root bound gives support ≥∏(p−b_i) for a selected leading monomial b, whose weighted degree ≤j. Conversely a product of b_i distinct root factors in each digit attains that number. The numerical minimum can be found greedily: sort b in descending order against ascending weights without increasing cost or changing the product. Whenever some earlier coordinate is below p−1 and a later coordinate is positive, transfer one unit from the latter to the former; cost does not increase, and product strictly decreases because the earlier exponent is at least the later. This yields fully saturated cheap coordinates, then at most one partial exponent. Increasing that partial exponent subject to the budget only lowers the product. Thus the greedy allocation is optimal.

The same minimum is attained even by an actual product of L−j factors X^v−1: use y_i^(q−1−b_i) from the standard basis, for the optimal digit exponents b. If there is unused budget (less than the next digit weight), the monomial may have more than L−j factors; however for j<L the next unsaturated digit of an individual coordinate can be changed to spend the remaining budget via a carry only by altering the greedy allocation. So the equality claim is for products with at least L−j factors; for products of exactly L−j factors the lower bound always holds, and attainment is guaranteed when the greedy cost equals j. This distinction matters at a prime-power boundary.

Deleting j factors from a nonzero full-length product leaves a nonzero element of I^(L−j); hence its signed coefficient support, and therefore its actual subset-sum support, contains at least the above number of vectors. At j=0 it covers all q^n. At q=p and j≤L, greedy uses consecutive full digits, yielding p^(n−a−1)(p−c) for j=a(p−1)+c < L. At q=4,n=2, j=0..6 the minimum support sequence is 16,8,4,4,2,2,1. The plateaux are literal carry-weight effects rather than ordinary unweighted Boolean degree.

Finite replay: 20,476 coefficient/minimum comparisons, including direct signed binomial coefficients for primes 2,3,5,7 and q≤125, and 54,159 digit exponent allocations for small (p,e,n). No Lean build. The proof is about signed group-ring support; it does not assert that all subset sums disappear wherever a signed coefficient vanishes.

Historical roots:
- [Rule90 arbitrary stencil Frobenius lifts](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/research/rule90_arbitrary_stencil_frobenius_lifts_abelian_group_rings_20261214.md): group-ring translations and Frobenius become base-p digit clocks here.
- [Gilbreath Pascal aligned band Ferrers weights](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/research/gilbreath-pascal-aligned-band-ferrers-erasure-weights.md): the weighted leading digit, not merely Hamming weight, determines the sharp obstruction.
- [Ramanujan's Pascal footprint](https://github.com/eliottcassidy2000/math/blob/4c24352ecc106d27e9f1027d1e816f364c701397/research/ramanujan-gilbreath-output-erasure-pascal-footprint.md): the same product lower bound on a named cylinder emerges from actual digit roots rather than arbitrary codeword support.
This gives a precise prime versus prime-power dictionary for the source's full-length basis selection; it can be combined with Fermat's base-rotation and carry-bank work, but is not a general Collatz or Gilbreath proof.
