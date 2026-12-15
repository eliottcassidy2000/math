# The −123 orientation twist also has exactly rank one

The [−3 fixed-twist rank theorem](https://github.com/eliottcassidy2000/math/blob/a377b2d454360da168bc397b128f21812c4750fc/research/berggren-minus-three-orientation-rank-one-and-tree-sparsity.md) has a companion for the other marked twist, −123. It is rationally pointed at t=4, since Q(4)=123, and its Jacobian can be written
```
E: y²=x(x−123)(x+492).
```
The point (−2,350) lies on E. At good primes 7 and 11 the point counts are 4 and 8, so the torsion is exactly rational full two-torsion; this point is not torsion.

## The rank upper bound needs only 2 and 3

Use the full-two-torsion Kummer pair (x,x−123) in rational square classes. At a negative valuation all three factors coincide in local square class (equality of their leading units at odd primes; the only exception for this local valuation shorthand at 2 is handled below). Their squared product forces even valuation. At nonnegative valuation a prime outside the differences of the roots cannot divide its one factor oddly. Thus the first entry is supported on {2,3,41}, the second on {3,5,41}, and their real signs agree. There are 128 initial named pairs.

For x integral at 2 use x mod 256 outside root balls mod 64. Inside a root ball the two other factors have the root-value square classes and the product forces the remaining one. At x of negative 2-adic valuation, that valuation is even, so it is at most −2. If it is ≤−4 all three factors have the same square class, necessarily trivial. At valuation −2, write x=u/4 with u odd. Then x and x−123 have respective normalized odd parts u and u−492≡u+4 mod 8, while x+492 has odd part u+1968≡u mod 8. Their square product forces u≡5, so the only extra pair is (5,1), which is explicitly included in the finite calculation. At 3 use x mod 9 outside the root balls mod 9, since all root differences have v₃=1. The root balls reduce to torsion images by the same argument. Negative valuations at 3 give the trivial pair.

These two local tests leave exactly eight named pairs:
```
(1,1), (2,615), (123,5), (246,123),
(−1,−123), (−2,−5), (−123,−615), (−246,−1).
```
Thus rank≤1 by injectivity of the Kummer map and full rational 2-torsion; the displayed point gives rank≥1. In particular both −3 and −123 give infinitely many rational Berggren parents returning in every finite neighborhood of their respective pointed parent, but only O(√d) up to level d even though their local spine and volume-collar densities differ. The proof does not count integral parents on the marked Fermat spine.

```js
const roots=[0,123,-492];
function cls(x,p){let v=0;while(x%p===0){x/=p;v^=1}const M=p===2?8:p,u=(x%M+M)%M;return [v,p===2?u:u===1?1:-1];}
const mul=(a,b,p)=>[(a[0]+b[0])%2,p===2?a[1]*b[1]%8:a[1]*b[1]];
const key=(a,b)=>a.join(',')+';'+b.join(',');
function loc(p,J,k){
 const S=new Set(['0,1;0,1']); if(p===2) S.add('0,5;0,1');
 for(let x=0;x<p**k;x++){
  if(roots.some(r=>(x-r)%p**J===0))continue;
  const z=roots.map(r=>cls(x-r,p)),w=mul(mul(z[0],z[1],p),z[2],p);
  if(w[0]===0&&w[1]===1)S.add(key(z[0],z[1]));
 }
 for(let i=0;i<3;i++){
  const z=roots.map((r,j)=>i===j?null:cls(roots[i]-r,p));
  z[i]=mul(z[(i+1)%3],z[(i+2)%3],p);S.add(key(z[0],z[1]));
 }
 return S;
}
const A=[1,2,3,6].flatMap(a=>[a,41*a]),B=[1,3,5,15].flatMap(a=>[a,41*a]);
let C=[];
for(const s of [1,-1])for(const a of A)for(const b of B)C.push([s*a,s*b]);
for(const [p,J,k] of [[2,6,8],[3,2,2]]){
 const S=loc(p,J,k);C=C.filter(([a,b])=>S.has(key(cls(a,p),cls(b,p))));
}
if(JSON.stringify(C)!=='[[1,1],[2,615],[123,5],[246,123],[-1,-123],[-2,-5],[-123,-615],[-246,-1]]')throw C;
```
