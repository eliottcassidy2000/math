# Fifteen cyclic names: exact three-erasure localization

The common-frame [binary trace projector](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1ac091359540be57489bb343df997187b6923308/sources/riemann-witt-mod-two-precommitted-erasure-cyclic-trace-construction.md) has rank eight on fifteen names and tolerates three erasures modulo 2. The [cyclic lifting law](https://github.com/eliottcassidy2000/math/blob/7ca1dcc362a5dd235319738a7d8a2d7f894f6c02/research/littlewood-paley-witt-trace-cyclotomic-symmetry-lift.md) gives the unique lift and its quadratic coefficient field. Its exact new arithmetic cost is that **3, 5, 7, 11, 13, 17, 263** must all be inverted to retain the lift and tolerate up to three erasures; no other prime is needed. In particular 263 first appears on a consecutive triple of lost names, not in either of the smaller tests.

Take 2 as the generator x of F₂[x]/(x⁴+x+1) in the integer bit encoding. The trace-one exponents relative to x are E={3,6,7,9,11,12,13,14}. For a primitive fifteenth root ζ lifting this generator the scaled projector B=15P has circulant coefficients b_j=∑_(a∈E)ζ^(aj). Reducing those sums modulo Φ₁₅=x⁸−x⁷+x⁵−x⁴+x³−x+1 gives:
* b₀=8; b_j=−2 for nonzero multiples of 3, and b_j=2 for nonzero multiples of 5.
* b_j=ω for j∈{1,2,4,8} and b_j=−1−ω for the negative of this set. Here ω=1−2ζ−ζ²+ζ³−2ζ⁴+ζ⁵−ζ⁷, with ω²+ω+4=0.

The coefficient field is ℚ(√−15). Its conjugation takes B to Bᵀ, so **all** principal minors of I−P are rational, not just those through size three. Write D=15I−B. Every one-name minor of D is 7 and every two-name minor is 45 (all opposite off-diagonal products are 4). A triple with cyclic difference product Z=b_(i−j)b_(j−k)b_(k−i) has determinant 7³−3·7·4−(Z+conj(Z))=259−Tr(Z). The exact ledger is:

| numerator over 15³ | representative | count containing name 0 | count of all triples |
|---:|:---|---:|---:|
| 243 | 0,5,10 | 1 | 5 |
| 245 | 0,1,3 | 24 | 120 |
| 255 | 0,1,6 | 24 | 120 |
| 263 | 0,1,2 | 12 | 60 |
| 273 | 0,1,5 | 12 | 60 |
| 275 | 0,1,4 | 18 | 90 |

The count scales by 15/3 because each translation has equal incidence and each triple has three named points. The ledger can be reproduced in the quadratic ring with:
```js
const a=[[8,0],[0,1],[0,1],[-2,0],[0,1],[2,0],[-2,0],[-1,-1],
         [0,1],[-2,0],[2,0],[-1,-1],[-2,0],[-1,-1],[-1,-1]];
const mul=([s,t],[u,v])=>[s*u-4*t*v,s*v+t*u-t*v];
const counts={};
for(let i=1;i<15;i++)for(let j=i+1;j<15;j++){
  let [s,t]=mul(mul(a[15-i],a[(15+i-j)%15]),a[j]);
  let d=259-(2*s-t);
  counts[d]=(counts[d]||0)+1;
}
if(JSON.stringify(counts)!=='{"243":1,"245":24,"255":24,"263":12,"273":12,"275":18}')throw Error("ledger");
```
  
A one- or two-erasure determinant here is 7/15 or 1/5. Factoring the six triple numerators and retaining the denominator primes gives the stated set; 263 is prime by trial division through 13. A rational integer is a unit at every prime of the coefficient ring over an un-inverted rational prime only when it is coprime to that prime, so these localizations are necessary and sufficient. In particular the reduction at 263 fails even though the diagonal, all two-name tests and the defining Fourier denominators are units there.

The [older odd-cycle atlas](https://github.com/eliottcassidy2000/math/blob/a0817df94b94e8fe207ee832644de8db8602da8f/05-knowledge/hypotheses/HYP-2878-apex7-odd-cycle-E7-holes-unify-forbidden-7-and-LRC.md) records how small induced cycle supports can distinguish nearby metagraph settings. This transfer is literal only at the level of the marked 3-cycle product in a determinant expansion. Modulo 2, the support girth alone handles the three-erasure test; over the number field, the weighted trace of the cycle, including the lifted entries invisible mod two, is needed. This is an exact result about the canonical cyclic lift, not a prohibition on nonsymmetric integral rank-eight banks and not a frame extracted from Lean.
