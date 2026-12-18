# An exact finite-exception test for the last live Pell spill

The [exact residue class](./pell-collatz-last-live-spill-exact-dyadic-gate-density.md) determines all eventual reversals in the last live spill, at each depth h. It leaves possible small-height exceptions inside that class. An odd-residue compiler can now test the exceptions without enumerating Pell indices, and proves that through h=2048 the only exception among *all positive integer inputs* is the tie h=1,y=1.

Write E=B_h, d=3^h and C+1=2^E c, with positive odd c given by the previous descending-power compiler. In the winning residue class the minus word is fixed, and e=v₂(dy+1)=E+j for some j≥1. Set x=(dy+1)/2^(E+j), the last plus output (odd). The last minus output is then

    (dy−C)/2^E=2^j x−c.

Thus failure of strict reversal inside the predicted class is exactly (2^j−1)x≤c. This immediately bounds j by log₂(c+1), not by 2-adic input precision or Pell height. In each fixed j there is another exact condition: x must be odd and satisfy 2^(E+j)x≡1 mod d. Let m_j be the smallest positive odd solution, found by inversion modulo d and changing parity by adding d when necessary. Then there is any exception at j iff (2^j−1)m_j≤c; all exceptions use the further odd representatives at spacing 2d that obey the same bound. Conversely they all give positive odd integer inputs y, since (2^(E+j)x−1)/d is positive, integral and odd; their exact valuation and their named minus word follow from the previous gate.

For h=1 through 2048 the only successful filter is (h,E,j,c,x,y)=(1,1,1,1,1,1), a tie rather than opposite order. This is an exact low-depth finite census across unbounded input height. The analytic filter works at every depth; the absence of further exceptional depths beyond 2048 is not asserted. The allowed integer input set here includes the actual Pell input set and need not equal it.

```js
const found=[];
for(let h=1;h<=2048;h++){
 const d=3n**BigInt(h);let c=1n,B=0,p=d;
 for(let j=0;j<h;j++){p/=3n;c+=p;while(!(c&1n)){c>>=1n;B++;}}
 const inv=(d+1n)/2n;let k=1n;
 for(let j=0;j<B;j++)k=k*inv%d;
 for(let e=1;(1n<<BigInt(e))-1n<=c;e++){
  k=k*inv%d;
  const m=k&1n?k:k+d;
  if(m*((1n<<BigInt(e))-1n)<=c)
    found.push([h,B,e,String(c),String(m),String((m*(1n<<BigInt(B+e))-1n)/d)]);
 }
}
if(JSON.stringify(found)!=='[[1,1,1,"1","1","1"]]')throw Error(JSON.stringify(found));
```
