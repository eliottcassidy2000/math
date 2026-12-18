# Full scaled fold fans at the two first-break extremizers

Continue [Neményi's first scaled fold](./gilbreath-depth118-first-scaled-signed-fold.md). Keep precisely its two attaining offset lists. The first kink does not exhaust the analysis: one can track every later gate with rational interval arithmetic, without assuming that the original signs return.

For each output in order (giant, following one, following two, following three), count maximal affine pieces on the nonnegative scale ray and distinct zeros:

| appended marks | affine pieces | zeros | final slopes |
|---|---|---|---|
| four | 8,20,33,68 | 3,6,5,12 | 1,0,50,48 |
| six | 16,37,70,155 | 5,6,14,29 | 41,40,1,0 |

Thus the second output on the four-mark extremizer and the fourth on the six-mark extremizer each become **constant on a final infinite interval**, even though another recorded output grows without bound. They are genuine cancellations, not saturation of the original giant. The respective constants are 166153499473114484112975882535043072 and 789229122497293799536635442041454594. In either layout the initial kink and eventual tail are different signed chambers. The fourth six-mark output has 155 pieces, with 29 distinct zeros before its positive constant tail.

Proof and algorithm: on a common scale interval store each old-side driver as a pair (intercept,slope). Form all differences for the next row, split at their exact rational roots **within** the interval, and choose each sign immediately to the right of the new left endpoint. This gives the correct affine expressions on every subinterval, and continuity gives the endpoints. Propagate until the same four named outputs are recorded; merge adjacent equal affine pieces for each output separately. An absolute-difference output that is nonnegative on an interval can hit zero in its interior only if identically zero. None of the final observed affine pieces is identically zero, so zero counting amounts to checking the listed left endpoints. The unbounded final interval is included; there is no numerical cutoff. This is an exact analysis of two synthetic layouts, not a search over all possible prime appends.

The method combines [the signed polynomial decoder](./hardy-gilbreath-depth118-post-giant-invertible-polynomial-code.md) with the [weighted fold tiles](./gilbreath-weighted-fold-tiles-after-zero-contraction.md): use the signed chart for fast local propagation, but keep interval walls and recalculate the attached sign at each crossing. The [same-side budget versus first-crossing distinction](./collatz-pell-signed-second-exit-half-density.md) applies here too: recovering an eventual positive value does not locate its prior zeros.

```js
const F=(()=>{
const G=[332306998946228968225951765070086145n,166153499473114484112975882535043073n,249230249209671726169463823802564609n,207691874341393105141219853168803841n];
const ZERO=[0n,1n], gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
function rat(a,b){if(b<0n){a=-a;b=-b;}const g=gcd(a,b);return[a/g,b/g];}
function cmp(a,b){if(!a)return b?1:0;if(!b)return-1;const d=a[0]*b[1]-b[0]*a[1];return d===0n?0:d<0n?-1:1;}
const fmt=x=>x?x.join("/"):"infinity";
function compute(o){
 const h=o.length,c=[];
 let x=o.map((v,i)=>BigInt((v-(o[i-1]||0))/2));
 while(x.length){c.push(x[0]);x=x.slice(1).map((v,i)=>v>x[i]?v-x[i]:x[i]-v);}
 let S=[{l:ZERO,r:null,a:G.map(b=>[b,0n]),Y:[]}];
 for(let t=0;t<h+3;t++){
  let T=[];
  for(const {l,r,a,Y} of S){
   const d=Array(4).fill(null),delta=(u,v)=>[u[0]-v[0],u[1]-v[1]];
   if(t<h)d[0]=delta(a[0],[0n,c[t]]);
   for(let j=1;j<4;j++)if(a[j-1]&&a[j])d[j]=delta(a[j-1],a[j]);
   const cut=[l,r];for(const e of d)if(e&&e[1]){const q=rat(-e[0],e[1]);if(cmp(l,q)<0&&cmp(q,r)<0)cut.push(q);}
   const C=cut.sort(cmp).filter((v,i,X)=>!i||cmp(v,X[i-1])!==0);
   for(let i=1;i<C.length;i++){
    const L=C[i-1],R=C[i],a=d.map(v=>{
     if(!v)return null;
     const q=v[0]*L[1]+v[1]*L[0];
     return q<0n||q===0n&&v[1]<0n?v.map(x=>-x):v;
    });
    T.push({l:L,r:R,a,Y:t<h-1?Y:[...Y,a[t-h+1]]});
   }
  } S=T;
 }
 const fans=[];
 for(let i=0;i<4;i++){
  let rows=S.map(z=>[z.l,z.Y[i]]).filter((z,j,A)=>!j||z[1].join()!==A[j-1][1].join());
  fans.push(rows.map(([x,y])=>[fmt(x),...y.map(String)]));
 }
 return fans;
}
return [[6,132,134,144],[6,114,116,132,134,144]].map(compute);})();
const shapes=F.map(Y=>Y.map(rows=>{
 const z=rows.filter(([x,b,m])=>{const [i,j]=x.split('/').map(BigInt);return BigInt(b)*j+BigInt(m)*i===0n;});
 if(rows.some(([_,b,m])=>b==='0'&&m==='0'))throw Error('zero interval');
 return [rows.length,z.length,+rows.at(-1)[2]];
}));
if(JSON.stringify(shapes)!=="[[[8,3,1],[20,6,0],[33,5,50],[68,12,48]],[[16,5,41],[37,6,40],[70,14,1],[155,29,0]]]")throw Error("fan");
console.log(shapes);
```
