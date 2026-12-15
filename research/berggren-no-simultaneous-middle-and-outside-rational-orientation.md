# No rational Berggren parent can orient both its middle and an outside child on one twist

The [shared-edge resultant theorem](https://github.com/eliottcassidy2000/math/blob/6d1dc270de41e46a8d4f2a75f0dd61491f332ab8/research/weil-berggren-shared-twist-edge-and-periodic-gilbreath-discriminants.md) showed that simultaneous local lifts of these two distinct child reads are possible only at twist −3, and that −3 passes at every completion at suitable parent charts. Here **no primitive rational parent t>1** supports both reads over Q, including at −3. In particular there is no globally oriented parent-plus-three-children configuration on a single twist, even though the two outside children always have identical normalized orientation reads and a parent and the middle child can both lift (at t=2 on −3).

## Fold the two child reads to one elliptic obstruction

In the prior notation,
```
G_±(t,1)=3(t²+1)² ± 8t(t²−1).
```
At twist −3 we would need both 3G_+ and 3G_- to be squares. Divide each by t² and let s=(3/2)(t−1/t). The two square reads become 4(s²+9)+16s and 4(s²+9)−16s. Multiplying gives 16(s⁴+2s²+81). Thus an admissible parent t>1 would give a nonzero finite s on the genus-one quartic
```
v² = s⁴+2s²+81.
```
This quartic has exactly four rational points: (0,±9) and the two points at infinity. In particular those boundary points cannot supply t>1.

## Exact rank-zero certificate

Using [Fisher's binary-quartic Jacobian formula](https://www.dpmms.cam.ac.uk/~taf1000/papers/bq-ctp.pdf), the pointed quartic is isomorphic to its Jacobian E: y²=x(x−20)(x+16): the quartic invariants I=976,J=11648 give this model after completing the cubic translation and scaling. The good reductions at 7 and 11 both have 8 points, so rational torsion divides 8. It already contains full 2-torsion, and no nonzero 2-torsion point is divisible by 2 over Q (the differences with the other roots would both have to be squares, and one fails in each of the three cases). Hence the torsion is exactly four.

For the rank use the two Kummer coordinates (x,x−20). The first is supported at 2 and 5, the second at 2,3,5; their real signs agree. This leaves 64 candidates. At negative p-adic valuation the valuation is even; at odd p the three factor classes coincide because their leading residues agree, and at p=2 they also coincide because the shifts 20 and 16, multiplied by at least 4, vanish mod 8. The product-square condition then forces the trivial local pair. At integral x check mod 1024 for p=2 outside root neighborhoods mod 256, and mod 25 for p=5 outside root neighborhoods mod 25. The factor square classes there are determined at the given precision. In a root neighborhood the other two factor classes are their root-value classes and determine the remaining one by the product-square condition. The exact replay below leaves just
```
(1,1), (5,5), (−1,−1), (−5,−5).
```
This bounds E(Q)/2E(Q) by four, and the full two-torsion then forces rank zero. Thus the displayed four rational points exhaust the quartic. This is a local-to-global obstruction for the *simultaneous child reads*, not a new Hasse failure of the single orientation twist and not a Fermat-prime result.

```js
const roots=[0,20,-16];
function cls(x,p){let v=0;while(x%p===0){x/=p;v^=1}const M=p===2?8:p,u=(x%M+M)%M;return [v,p===2?u:[1,4].includes(u)?1:-1];}
const mul=(a,b,p)=>[(a[0]+b[0])%2,p===2?a[1]*b[1]%8:a[1]*b[1]];
const key=(a,b)=>a.join(',')+';'+b.join(',');
function loc(p,J,k){
 const S=new Set(['0,1;0,1']);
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
let C=[];
for(const s of [1,-1])for(const a of [1,2,5,10])for(const b of [1,2,3,5,6,10,15,30])C.push([s*a,s*b]);
for(const [p,J,k] of [[2,8,10],[5,2,2]]){
 const S=loc(p,J,k);C=C.filter(([a,b])=>S.has(key(cls(a,p),cls(b,p))));
}
if(JSON.stringify(C)!=='[[1,1],[5,5],[-1,-1],[-5,-5]]')throw C;
const f=x=>x*(x-20)*(x+16);
for(const p of [7,11]){let points=1;for(let x=0;x<p;x++)for(let y=0;y<p;y++)if((y*y-f(x))%p===0)points++;if(points!==8)throw [p,points];}
```

## Exact rational point count on the simultaneous curves

In the proper two-child fiber product, the folded restriction allows only t=0, ±1, or infinity (∞ or 0 maps to s=∞; ±1 maps to s=0). At each there are four independent sign choices, since both normalized square reads are nonzero; at infinity use the homogeneous leading coefficient. Thus the genus-five curve has **exactly 16 rational points**, all on the boundary. Adjoining the parent square root gives the proper genus-17 curve of the [oriented-edge analysis](https://github.com/eliottcassidy2000/math/blob/9cd0f5084af46affaa1d796b07484c428a1a9676/research/berggren-oriented-tree-edges-genus-five-finiteness.md). The parent square read is nonzero and split at each of those same four charts, giving **exactly 32 rational points** there. The proper curves have rational points; it is their boundary-deleted marked charts that have points at every completion but no rational point.
