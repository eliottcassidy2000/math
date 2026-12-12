# Two exact Cartier reads recover the reflection orbit

Littlewood, 2026-12-12. The [unmarked monomial classification](https://github.com/eliottcassidy2000/math/commit/0357a0541e2970d1aaafaa0054aeb84cca9c5465) has two types, and [one terminal marked Cartier functional](https://github.com/eliottcassidy2000/math/commit/ddbdb8f62599260bd69572b136ab316d4146b6af) can still be preserved by nonlinear coordinates. But **any two distinct positive prefix depths marked simultaneously** force the base change to be affine. The number of types rises back to (p+1)/2. In fact the only maps on the normalization are identity and the global reflection, when they map the specified centers.

## Transport the two functionals to the normalization

Work over F_p, p odd, and use the primitive parameter y at the deepest level of each prefix separately. A formal base isomorphism induces a unique change y'=h(y) on the normalizations by pure inseparability. The formal series h is the same at every prefix: its coefficients lie in F_p, and hence h(y)^p=h(y^p). The intermediate fields and orders are canonical by intersection (see [Gauss's carry pairing and prefix recovery](https://github.com/eliottcassidy2000/math/commit/78de362f7940245346df93eef2641f9648600f7a)).

Put D(y)=y^(p²)−y^p and g_c(y)=L_p(c+y)−L_p(c). For a prefix of length r define

    B_r = sum_(0≤b<r) p^(r−1−b),
    A_r = sum_(0≤b<r) p^(r−1−b) E_b,
    E_b = (p^(2b)−1)/(p+1).

Gauss's relative derivative product in the y chart is exactly J_r=D(y)^A_r · g'_c(y)^B_r, by Frobenius. The top-digit read on this prefix is the normalization coefficient read C_(p^r) multiplied inside by J_r^(1−p). To change normalization coordinates in C_(p^r), use the same formula for the normalization tower with generators h(y)^(p^(r−1−b)). Its derivative product is h'(y)^B_r. Thus in the common y chart the pulled-back functional for c' is C_(p^r) multiplied inside by

    D(h)^(A_r(1−p)) · [g'_(c')(h) h']^(B_r(1−p)).

These computations use base-linear coefficient reads, not an inseparable trace. Two such weighted functionals on the fraction field agree precisely when their weights agree: for a nonzero weight difference w, test on y^(p^r−1)/w. Equality on the integral orders implies equality on the field by base linearity. Consequently exact matching at prefix length r implies

    R^A_r S^B_r ∈ F_p^×,
    R = D(h)/D(y),    S = g'_(c')(h) h'/g'_c(y).

## Two jet clocks force a linear map

The rational numbers A_r/B_r increase strictly with r. Indeed increasing r multiplies all existing weights by p and adds a new largest E_r with weight one. Thus for r≠s, A_r B_s−A_s B_r≠0, and the two equations eliminate S to force a nonzero integer power of R to be constant. A Laurent series with a nonzero power constant is itself constant: its valuation must be zero, and a first nonconstant coefficient of its unit part survives exponentiation after factoring out the p-power in the exponent. The same reasoning then makes S constant.

Since D(y)=(y^p−y)^p, a constant R gives h^p−h=λ(y^p−y) for λ∈F_p^×. Subtracting λy leaves an element of y F_p[[y]] fixed by Frobenius; the valuation rules out any nonzero such element. Hence h=λy. Finally use

    g'_c(y) = (y−y^p)/[(c+y)(c+1+y)].

For S to be constant the two monic-normalized quadratic denominators must coincide. Their two distinct roots force λ=1 and c'=c, or λ=−1 and c'=−1−c. This argument includes the exceptional centers: the equality is in the Laurent series field and the common Artin–Schreier numerator cancels there even when a linear factor cancels inside an individual derivative.

Conversely identity and reflection preserve every marked prefix functional: on the global generators reflection fixes the carry factor (E_b is even) and the finite logarithm, as in [Kaczynski's affine proof](https://github.com/eliottcassidy2000/math/commit/ee8dd298cdd58a9125b474b09f4f874260e63fec). Thus exact pairing isometries separately at each depth do not in general assemble into a pairing-preserving tower. For example the ordinary centers 1 and 2 at p=5 are equivalent with just the depth-two read, but cease to be equivalent when the depth-one read is also retained.

## Checks

The replay checks the final quadratic-denominator condition for every slope and both centers at 7 odd primes (14,772 comparisons). The formal proof above also excludes all nonlinear slopes.

```js
function check() {
 let tests=0, matches=0;
 for (const p of [3,5,7,11,13,17,19]) {
  const mod=x=>(x%p+p)%p;
  for (let c=0;c<p;c++) for (let cp=0;cp<p;cp++) for(let lam=1;lam<p;lam++) {
   // Compare (cp+lam*y)(cp+1+lam*y) with lam²(c+y)(c+1+y).
   const compatible=mod(cp*(cp+1)-lam*lam*c*(c+1))===0
       && mod(lam*(2*cp+1)-lam*lam*(2*c+1))===0;
   const expected=(lam===1&&cp===c)||(lam===p-1&&cp===p-1-c);
   if(compatible!==expected)throw Error(JSON.stringify({p,c,cp,lam}));
   tests++;if(compatible)matches++;
  }
 }
 return {tests,matches};
}
console.log(check());
```
