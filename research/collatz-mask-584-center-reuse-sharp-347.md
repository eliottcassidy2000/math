# Exactly 347 additional center conditions for the 888-product bank

Fix the [distance-192 repeated-increment bank and forced centers](https://github.com/eliottcassidy2000/math/blob/d4f61c71be68b98985ef3aad3f36d821d2497830/research/collatz-mask-584-forced-centers-cross-mask-reuse.md). This is the particular multiset formed from 24 copies of the 37-read increment. Seed the 72 forced mask-584 centers. In the ordinary CRT center-sharing model, **exactly 347 new prime conditions are needed on either rail**. Moreover **76 of those new centers are mandatory** in every optimum. This does not optimize over other 888-cell codes, allow primes from the finite exceptional set, or give a square-root aperture.

## Exact weighted shortage

After collecting the forced products, let the residual product demands be d_a. Give weight 2 to masks 3,5,9,48,72,208,386, weight 1 to masks 36 and 768, and weight zero to the other masks. The weighted residual demand is 870 on both rails; the rails' different residual mask-260 counts have weight zero.

An unseeded center contributes the sum of these weights over all the distinct products at that center, without capping at the remaining demand; this can only overestimate what is useful. Call that weight c_K. The complete exact histogram on either rail is:
```
c_K       0    1    2   4  5  6  8
centers 527  115  981  64  1 10  1
```
Hence the sum over the whole unseeded stock of max(c_K−2,0) is 177. If a feasible bank uses k new centers, its available weight is at most 2k+177 and must be at least 870. Therefore k≥ceil(693/2)=347. The original greedy 347-center construction supplies the matching upper bound. Both counts refer to selecting centers first; any selected product in one center uses that center's prime condition.

At k=347 the inequality has just one unit of slack. Omitting any center with c_K>2 would lose at least two units of excess credit, so all 76 such centers occur in every optimum. Similarly a weight-zero center cannot be chosen, and at most one weight-one center can be chosen. The aggregate weighted overfill can also be at most one. This says more than the raw 347 count: cheap-looking choices later in a greedy ordering cannot replace any of the high-charge centers.

The proof keeps the [original root and center model](https://github.com/eliottcassidy2000/math/blob/e05c5d47fe62c71e0f1b254aee406e725903a424/research/collatz-moving-root-exact-thirty-wrap-stock-horizon-192.md). One CRT prime outside the fixed exceptions can serve several products exactly when their affine centers agree. The resulting products are distinct and jointly factor in the common square on infinite progressions. The [finite-stock cut certificate](https://github.com/eliottcassidy2000/math/blob/804781d857360fe15442ec8b9121e367b4b732c8/research/collatz-moving-root-middle-stock-six-slope-exact-interval.md) suggests the analogous move on centers: charge a uniform baseline then account for the finite stock that beats it.

## Replay

The census and greedy selection are from the linked center-reuse method. The new checks are the nine weights, the complete excess histogram, and the resulting exact lower bound. No floating-point optimizer is part of the certificate: product and center keys are integers or reduced rational pairs in the stated reference roots.

```js
const Z=[[1,1,0],[21,11,102],[26,11,153],[27,22,51],[126,121,51],[156,121,357],[216,121,969],[336,121,2193],[16,11,51],[36,11,255]];

function census(neg){
 const M=neg?(1536*242*2000-373421865-12):373421865;
 const O=Z.map(([a,b,d])=>(a*M+(neg?12*(a-b)-d:d))/b);
 const G=new Map();
 for(let i=0;i<10;i++)for(let j=1;j<=30;j++)for(let P=j*O[i];P<j*(O[i]+12)&&P<31*M;P++){
 const v=G.get(P)??[0,j*Z[i][0]*242/Z[i][1]];
 if(v[1]!==j*Z[i][0]*242/Z[i][1])throw Error("slopes");
 v[0]|=1<<i;G.set(P,v);
 }
 const B=new Map([...G].filter(([P,[a,k]])=>a===584).map(([P])=>[P,[]]));
 for(const [P,[a,n]] of G){if(a===584)continue;
 const t=P*4752/n;if(!Number.isInteger(t)||!B.has(t))continue;
 B.get(t).push([a,n,P]);
 }
 return [M,O,[...B].filter(x=>x[1].length),G,B];
}
const W=new Map([[1,1],[3,2],[5,3],[9,2],[2,1],[530,1],[386,4],[36,4],[260,1],[8,1],[520,1],[72,1],[584,3],[144,1],[80,1],[208,2],[48,3],[96,1],[128,1],[768,3]].map(([a,n])=>[a,n*24]));
function cover(neg){
 const [M,O,B,G,anchor]=census(neg),d=new Map(W), R=new Map();
 for(const [P] of anchor)d.set(584,(d.get(584)??0)-1);
 for(const [P,v] of B)for(const [a] of v)if(d.has(a)&&d.get(a)>0)d.set(a,d.get(a)-1);
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 for(const [P,[a,n]] of G){
   if(!d.has(a)||d.get(a)===0||(P*4752%n===0&&anchor.has(P*4752/n)))continue;
   const h=gcd(P,n),key=[P/h,n/h].join("/");
   if(!R.has(key))R.set(key,new Map());
   const V=R.get(key);V.set(a,(V.get(a)??0)+1);
 }
 const w=new Map([[3,2],[5,2],[9,2],[36,1],[48,2],[72,2],[208,2],[386,2],[768,1]]);
 const wt=C=>[...C].reduce((s,[a,n])=>s+n*(w.get(a)??0),0);
 const hist=new Map();
 for(const C of R.values()){const t=wt(C);hist.set(t,(hist.get(t)??0)+1);}
 const tax=[...hist].reduce((s,[t,n])=>s+n*Math.max(0,t-2),0);
 if(wt(d)!==870||tax!==177||[...hist].sort((a,b)=>a[0]-b[0]).map(x=>x.join(":")).join(",")!=="0:527,1:115,2:981,4:64,5:1,6:10,8:1")throw Error("dual census");
 const ret=[],M0=new Map(d);
 for(const C of R.values())if((C.get(5)??0)+(C.get(386)??0)>1)throw Error('center packing');
 for(const [a,v] of M0)if(!v)M0.delete(a);
 while([...d.values()].some(x=>x>0)){
 let best=0,key=null;
 for(const [K,C] of R){
  const v=[...C].reduce((z,[a,n])=>z+Math.min(n,d.get(a)),0);
  if(v>best){best=v;key=K;}
 }
 if(!key)throw Error("no cover");
 const C=R.get(key);for(const [a,n] of C)d.set(a,Math.max(0,d.get(a)-n));
 ret.push([key,[...C]]);R.delete(key);
 }
 return [M,[...M0],ret];
}

for(const neg of [false,true]){
 const [M,d,chosen]=cover(neg);
 if(chosen.length!==347||888-d.reduce((s,x)=>s+x[1],0)!==(neg?288:287))throw Error("primal");
}
```
