# The optimal period-21 sensors: 256 rules

The [shared-wheel background period 21](https://github.com/eliottcassidy2000/math/blob/3af7073ad655a6b5fbe1f0a9a05599929143356b/research/gilbreath-gap-nine-period-twenty-one-shared-clock.md) requires exactly the exceptions at 4,12,16. There are **256** working bits with exactly these exceptions, or **128** up to global complement. This accidentally agrees with the count at period 15, but gives a different freedom budget: four possible assignments to the seven pinned values, times six genuinely free background residues (5,11,14,15,17,20). The four assignments, with low bit at 2 and order (2,4,6,8,10,12,16), are 6,43,84,121 in decimal. The code prints or checks the remaining bits directly. This concerns the common-start wheel model only.

For the lower bound, the 16 pinned-value/background-residue edges in the replay are realized by true common-wheel families. Increasing the unique large value by any nonnegative multiple of 21 times the wheel product leaves its symbol order and both first-failure depths intact (the replay checks the signs on the full affine ray). Consequently even arbitrary finite perturbations cannot evade those edges. Three pinned-pinned edges finish the constraints. The free dimensions come from solving these elementary two-color constraints, not from projecting a monotone quantizer. For the upper bound every resulting rule is tested against all 36 first-hit templates, using wheels at 3 and 7 for free ninth gaps, literal assignments for pinned ones, and exact inversion of the last fold when the tail is free.

## Replay

Append to the [36-template code](https://github.com/eliottcassidy2000/math/blob/a718387ce103ab3438f9fa99abaab6d003eb49ab/research/gilbreath-fourgram-one-record-chosen-comparison-and-fixed-three.md) with its final return removed.

```js
const P=[2,4,6,8,10,12,16],X=[4,12,16],W={"8,3":{"A":[1,2,4,8,10,8,10,8,197596542,10,8,10,2],"B":[1,2,4,8,10,8,197596542,10,8,10,8,10,2],"da":8,"db":6,"x":197596542,"M":111546435},"8,6":{"A":[1,2,4,8,10,8,10,8,149790927,10,8,10,2],"B":[1,2,4,8,10,8,149790927,10,8,10,8,10,2],"da":8,"db":6,"x":149790927,"M":111546435},"8,9":{"A":[1,2,4,8,10,8,10,8,124294599,10,8,10,8],"B":[1,2,4,8,10,8,124294599,10,8,10,8,10,8],"da":8,"db":6,"x":124294599,"M":111546435},"10,16":{"A":[1,2,4,8,10,8,10,8,161476744,8,10,8,1],"B":[1,2,4,8,10,8,161476744,8,10,8,10,8,1],"da":8,"db":6,"x":161476744,"M":111546435},"10,19":{"A":[1,2,4,8,10,8,10,8,113671129,8,10,8,4],"B":[1,2,4,8,10,8,113671129,8,10,8,10,8,4],"da":8,"db":6,"x":113671129,"M":111546435},"8,0":{"A":[1,2,4,8,16,2,4,8,111546435,16,2,4,8],"B":[1,2,4,8,111546435,16,2,4,8,16,2,4,8],"da":6,"db":4,"x":111546435,"M":111546435},"8,12":{"A":[1,2,4,8,16,2,4,8,143416845,16,2,4,8],"B":[1,2,4,8,143416845,16,2,4,8,16,2,4,8],"da":6,"db":4,"x":143416845,"M":111546435},"16,7":{"A":[1,2,4,8,16,2,4,8,215656441,2,4,8,1],"B":[1,2,4,8,215656441,2,4,8,16,2,4,8,1],"da":6,"db":4,"x":215656441,"M":111546435},"16,19":{"A":[1,2,4,8,16,2,4,8,135980416,2,4,8,1],"B":[1,2,4,8,135980416,2,4,8,16,2,4,8,1],"da":6,"db":4,"x":135980416,"M":111546435},"16,16":{"A":[1,2,4,8,16,2,4,8,183786031,2,4,8,16],"B":[1,2,4,8,183786031,2,4,8,16,2,4,8,16],"da":6,"db":4,"x":183786031,"M":111546435},"2,0":{"A":[1,2,4,8,16,2,4,8,200783583,4,8,16,2],"B":[1,2,4,8,200783583,4,8,16,2,4,8,16,2],"da":6,"db":4,"x":200783583,"M":111546435},"2,9":{"A":[1,2,4,8,16,2,4,8,168913173,4,8,16,2],"B":[1,2,4,8,168913173,4,8,16,2,4,8,16,2],"da":6,"db":4,"x":168913173,"M":111546435},"2,18":{"A":[1,2,4,8,16,2,4,8,137042763,4,8,16,2],"B":[1,2,4,8,137042763,4,8,16,2,4,8,16,2],"da":6,"db":4,"x":137042763,"M":111546435},"4,4":{"A":[1,2,4,8,16,2,4,8,218843482,8,16,2,4],"B":[1,2,4,8,218843482,8,16,2,4,8,16,2,4],"da":6,"db":4,"x":218843482,"M":111546435},"4,13":{"A":[1,2,4,8,16,2,4,8,186973072,8,16,2,4],"B":[1,2,4,8,186973072,8,16,2,4,8,16,2,4],"da":6,"db":4,"x":186973072,"M":111546435},"4,1":{"A":[1,2,4,8,16,2,4,8,155102662,8,16,2,155102662],"B":[1,2,4,8,155102662,8,16,2,4,8,16,2,155102662],"da":6,"db":4,"x":155102662,"M":111546435}},pins={"6,8":[[1,2,4,8,6,6,6,85,8,6,6,85,2],[1,2,4,8,6,6,85,8,6,6,6,85,2],7,6],"6,12":[[1,2,4,8,6,12,12,12,6,12,12,6,40],[1,2,4,8,6,12,12,6,12,12,12,6,40],13,12],"4,10":[[1,2,4,8,10,8,10,23,4,8,10,23,1],[1,2,4,8,10,23,4,8,10,8,10,23,1],7,5]};
const p=[2,3,5,7,11,13,17,19,23];
const off=w=>w.reduce((a,x)=>[...a,a.at(-1)+2*x],[0]);
const rec=w=>[w.slice(0,4),w.slice(-4),w.slice(3).map((_,i)=>w.slice(i,i+4).join()).sort()].join("|");
function depth(w,x=null){
 let a=w.map(z=>[z,+(x!==null&&z===x)]);
 for(let i=0;a.length;i++){
  if(a[0][0]!==1||a[0][1]!==0){if(a[0][0]===1)throw Error("ray");return i;}
  a=a.slice(1).map(([s,t],j)=>{let u=s-a[j][0],v=t-a[j][1];if(u*v<0)throw Error("slope");return u<0||v<0?[-u,-v]:[u,v];});
 }return 13;
}
function witness(a,b,d,e,x=null){
 const H=new Set([...off(a),...off(b)]);
 if(rec(a)!==rec(b)||d===e||depth(a,x)!==d||depth(b,x)!==e||H.size>28||p.some(q=>new Set([...H].map(v=>v%q)).size===q))throw Error("witness");
}
for(const [k,{A,B,da,db,x,M}] of Object.entries(W)){
 let [v,r]=k.split(",").map(Number);if([A[8],B[8]].sort((a,b)=>a-b).join()!==[v,x].sort((a,b)=>a-b).join()||x%21!==r||p.slice(1).some(q=>M%q))throw Error("residue");
 witness(A,B,da,db,x);
}
for(const [a,b,d,e] of Object.values(pins))witness(a,b,d,e);
const relation=Object.keys(W).map(k=>k.split(",").map(Number));
const good=[];
for(let c=0;c<128;c++){
 const g=x=>c>>P.indexOf(x)&1;if(Object.keys(pins).some(k=>{const [u,v]=k.split(",").map(Number);return g(u)===g(v);}))continue;
 const f=Array(21).fill(-1);let ok=true;
 for(const [x,r] of relation){if(f[r]===g(x)){ok=false;break;}f[r]=1-g(x);}
 if(!ok)continue;
 for(const x of P){if(X.includes(x)){if(f[x]!==1-g(x))throw Error("exception");}else if(f[x]===1-g(x)){ok=false;break;}else if(f[x]<0)f[x]=g(x);}
 if(ok)good.push([c,f]);
}
if(good.map(([c])=>c).join()!=="6,43,84,121"||good.some(([c,f])=>f.flatMap((v,i)=>v<0?[i]:[]).join()!=="5,11,14,15,17,20"))throw Error(JSON.stringify(good));
for(const [c,f] of good){const free=f.flatMap((v,i)=>v<0?[i]:[]);for(let z=0;z<64;z++){const bit9=x=>X.includes(x)?c>>P.indexOf(x)&1:f[x%21]>=0?f[x%21]:z>>free.indexOf(x%21)&1;const P9=[2,4,6,8,10,12,16], W9=[3,5,7,11,13,17,19,23];
function allowed9(a,b,V,ps){return ps.every(p=>ad(a,b,V.length,p,a.map(k=>V[k]===null?-1:V[k]%p),true));}
function depth9(w){for(let d=0;w.length;d++){if(w[0]!==1)return d;w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return 13;}
for(const [a,b,V0] of keep.values()){
 const v=V0.slice(),i=a[8],j=b[8];
 if(v[i]===null&&v[j]===null)throw Error("two free ninth gaps");
 const u=v[i]===null?i:v[j]===null?j:-1, fixed=v[i]??v[j];
 if(!P9.includes(fixed))throw Error("unlisted pin");
 if(u>=0){
   for(let r=0;r<21;r++){
     v[u]=r;
     if(allowed9(a,b,v,[3,7])&&bit9(r+42)===bit9(fixed))throw Error("free ninth gap fails");
   }
   v[u]=null;
 }
 for(const x of u<0?[0]:P9.filter(x=>!V0.includes(x))){
   if(u>=0)v[u]=x;
   if(bit9(v[i])!==bit9(v[j])||!allowed9(a,b,v,W9))continue;
   if([v[i],v[j]].sort((a,b)=>a-b).join(",")!=="8,12")throw Error("pin collision");
   const f=v.indexOf(null);
   if(f<0){
     if(depth9(a.map(i=>v[i]))!==depth9(b.map(i=>v[i])))throw Error("fixed tail collision");
     continue;
   }
   if(f!==v.lastIndexOf(null)||a.indexOf(f)!==12||b.indexOf(f)!==12)throw Error("not common tail");
   const p=a.slice(0,12).map(k=>v[k]),q=b.slice(0,12).map(k=>v[k]);
   if(depth9(p)!==13||depth9(q)!==13)throw Error("unsafe prefix");
   const aa=new Set(ex(p)),bb=new Set(ex(q));
   for(const z of new Set([...aa,...bb])){
     if(aa.has(z)===bb.has(z)||v.includes(z))continue;
     v[f]=z;
     if(allowed9(a,b,v,W9))throw Error("free tail collision");
     v[f]=null;
   }
 }
}
}}

```
