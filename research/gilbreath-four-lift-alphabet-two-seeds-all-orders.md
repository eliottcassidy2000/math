# Four quadratic lift types suffice at every Gilbreath filter order

In the [mixed quadratic filter](https://github.com/eliottcassidy2000/math/blob/233c0b0d6c0ebd9ade697547751ef43c46a6d296/research/gilbreath-mixed-quadratics-two-seed-bits-all-orders.md), all orders can use the same four lift types Q in {0,a,1+a,1+a²}. This restricts the alphabet, not the read budget: the formal two seed bits still use at most (m+1)^2 cells and the original working precision and depth. It does not bound the late forcing on actual prime gaps.

Write U²=a, S=1+a, Phi=1+a+a², and index F_i=US+Q_i by i=0,2,3,5 with Q as listed above. Let H mean the odd-in-U part. The only pair factors needed are
```
F0²=aS²,  F2²=aPhi,  F3²=S³,  F5²=S² Phi.
```
Direct multiplication gives the cores
```
H(S F0)       = U S²
H(S F0 F2 F3) = U a² S³
H(S F0 F3²)   = U S⁵
H(S F0 F2²)   = U a S² Phi.
```
For odd m≥5, fill with pairs of F0 and F3, using the first three cores. Up to monomials the attainable S-exponents form the three integer intervals
```
[m+1,m+1+(m−1)/2],
[m,m+(m−3)/2],
[m+2,m+2+(m−3)/2].
```
Their union is [m,(3m+1)/2]. Whenever this interval contains a power of two, the half-grid polynomial has two terms.

For the complementary range, use the last core and add r pairs of F0, t pairs of F2 and u pairs of F5. The resulting exponents of S and Phi are 2+2r+2u and 1+t+u. Equate them to a power of two P≥2 by setting r=(P−2)/2−u and t=P−1−u. The full odd order m=3+2(r+t+u) ranges over every odd integer in [2P+1,3P−1]. The polynomial is then a monomial times U(1+a³)^P, again with two terms.

To cover all odd m≥5 let K be the largest power of two not exceeding m. If the first interval misses 2K, then m≤(4K−3)/3. For K≥4, (4K−3)/3 ≤3K/2−1, so the second construction with P=K/2 applies; m≥K+1 because it is odd. Orders one and three can use just F0. At even order the original integer-grid cancellation and R=1 work unchanged. No new read locations are introduced by the core choices.

The useful transfer from typed cycle reads is to preserve the cyclotomic component and its dyadic multiplicity separately, then reuse the *same marked factor* in two roles. Here F5 supplies Phi together with two factors of S; it turns the last core into a tunable ternary stride without an extra lift type.

## Four types are also necessary for a fixed alphabet

For the eight formal choices Q_i with coefficient bits i=0,…,7, every three-element subset fails at some odd order at most 19. This includes smaller subsets by embedding them in a triple. The only odd half-grid terms come from the F-product, so the freely chosen integer-grid R cannot repair the failure. Here is a complete BigInt replay with bit j of a polynomial representing U^j.

```js
const F=Array.from({length:8},(_,i)=>10n^BigInt((i&1)|((i&2)<<1)|((i&4)<<2)));
function mul(x,y){let z=0n;while(y){if(y&1n)z^=x;y>>=1n;x<<=1n;}return z;}
function possible(m,L){
 function rec(k,i,x){
  if(!k){
   x^=x<<2n;
   let w=0;
   for(let j=1n;x>>j;j+=2n)w+=Number((x>>j)&1n);
   return w===2;
  }
  for(let j=i;j<L.length;j++)if(rec(k-1,j,mul(x,F[L[j]])))return true;
  return false;
 }
 return rec(m,0,1n);
}
let maxFail=0;
for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)for(let k=j+1;k<8;k++){
 let m=1;
 while(m<=19&&possible(m,[i,j,k]))m+=2;
 maxFail=Math.max(maxFail,m);
}
if(maxFail!==19)throw Error(maxFail);
```

This lower bound is for the two-half-grid-bit target at odd orders. It does not rule out three types if two integer-grid bits are allowed instead at orders whose half-grid part vanishes.
