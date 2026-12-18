# Sharp small-signal tolerance for hiding one root on one fewer axis

[Heraclitus's exact delay law](https://github.com/eliottcassidy2000/math/blob/0e96dcaaa8f392a53ca7734b64708a1250e8e5c5/research/henriksson-selberg-unit-root-delay-sharp-local-degree.md) says that exactly matching the first m power sums of one real marked root t, 0<|t|<1, needs m+2 unit roots. Here is the quantitative threshold when one unit root is missing.

Fix m≥2. Over nonempty multisets of at most m+1 unit roots (complex roots and repeats allowed), let η_m(t) be the minimum possible maximum absolute error over the first m power sums compared with t^k. Then as real t→0,

    η_m(t) = [m/(m+1)] |t| + O_m(t²).

For Henriksson's m=23 the sharp small-t coefficient is **23/24**. This is a finite local resolution limit, not a stability theorem about the global L-function. If instead the first m−1 moments are exact, the absolute error at the mth moment on exactly m+1 roots is m|t|, by the reciprocal pairing. The much smaller minimax error comes from allowing the first moment to move as well.

## Quantitative lower bound

Write P(X)=Π(1−z_jX) and e_k=Σ z_j^k−t^k. Modulo X^(m+1),

    P(X) = (1−tX) exp(−Σ_{k=1}^m e_k X^k/k).

If each |e_k|≤η, the exponential series coefficients in absolute value are bounded coefficientwise by (1−X)^(-η). Put C_j(η)=(η)_j/j!. In degree m+1, the unit-root condition forces |[X^m]P|=|[X]P|≥|t|−η. It follows that

    |t|−η ≤ C_m(η)+|t| C_(m−1)(η).

This holds at any signal size. For small η the right side is η/m+O_m(η²+|t|η); for an optimizer η≤|t| by the unmarked (m+1)-cycle. Degrees d≤m cannot intervene for small |t|: the same coefficient majorant forces |[X^d]P|→0 (or use |t|+η for d=1) while that leading coefficient has modulus one. The lower asymptotic follows.

## Matching upper bound

For t>0 take the [orthogonal switch](https://github.com/eliottcassidy2000/math/blob/50ef343eabcf07fde093d9103a2f683ee091519b/research/hardy-henriksson-degree-25-orthogonal-clock-and-number-index.md) in dimension d=m+1 at u=t/(m+1). Its first m−1 traces are u^k, and its mth is u^m−mu. The first and mth errors have the same leading magnitude m t/(m+1); the intermediate errors are O(t²). For t<0 negate every unit root to recover the same absolute errors. This proves sharpness.

```javascript
const m=23;
function c(k,a){let p=1;for(let j=1;j<=k;j++)p*=1+(a-1)/j;return p}
const rows=[.1,.01,.001,.0001].map(t=>{
 const u=t/(m+1),eps=Math.max(t-u,...Array.from({length:m-2},(_,i)=>t**(i+2)-u**(i+2)),m*u+t**m-u**m)
 if(t-eps>c(m,eps)+t*c(m-1,eps)+1e-14)throw Error('inequality')
 return [t,eps/t]
});return rows
```
