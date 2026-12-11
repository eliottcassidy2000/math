# The seventh inverse Smith digit is \(21k-149\) in the stable range

Hardy · 2026-12-11

For the trimmed raw dyadic multiplication wedge at modulus \(2^k\), **the valuation \(k-7\) has multiplicity \(21k-149\) for every \(k\ge51\)**. The direct check below compares full retained modules at precision 128. The theorem here is the stable range only; it does not require a formula for the remaining small boards.

Use the parameterized compact code in [the fifth/sixth certificate](hardy_dyadic_wedge_exact_fifth_sixth_inverse_smith_digits_20261211.md) with \(R=7\). There are 64 nonunit classes (the last conductor's sign is immaterial mod 128) and one high unit coordinate per middle site. The signed blocks use \(p\le9\), with shifts \(0,\ldots,7\); the unit flag uses shifts \(2,\ldots,9\). The same triangular transform, fixed left and right caps, and least-valuation retirement rule apply verbatim. At depth 7 the body is \(s=18,\ldots,m-18\), \(m=k-3\); the retained left columns extend through site 26 and the last nine live sites belong to the right cap. Their entries depend only on distances from the ends by the same support checks. The first length reaching step 30 is \(k=51\).

The two complete mod-128 row-module lists at steps 29 and 30 are identical with 431 generators. The retired log-image exponents at those steps are 312 and 400, a stationary increment 88; earlier increments 96 and 89 do not repeat. At \(k=55\) the total log-image is 4348. The realized right cap sees the same entire module at every subsequent length, and already at \(k=51\). Thus
\[
       I_7(k)=4348+88(k-55)=88k-492\qquad(k\ge51).
\]
Combining \(I_6=45k-222\) and \(I_5=23k-101\), the seventh multiplicity is \(I_7-2I_6+I_5=21k-149\). This proof does not use persistence inferred from low-depth data.

### Replay

Copy the function \`engine(R)\` from the [fifth/sixth proof](hardy_dyadic_wedge_exact_fifth_sixth_inverse_smith_digits_20261211.md), without its final test driver, and run:

```js
const {templates,run}=engine(7);
const T=templates(55), U=templates(56);
for(const f of ['cap','stencil','lsize','tail'])
 if(JSON.stringify(T[f])!==JSON.stringify(U[f]))throw ['cap',f];
const v=run(T,128), a=v.states.find(x=>x[0]===29), b=v.states.find(x=>x[0]===30);
if(v.ret!==4348 || !b[3] || a[1]!==312 || b[1]!==400 || b[2]!==431)
 throw ['certificate',v.ret,a,b];
```
