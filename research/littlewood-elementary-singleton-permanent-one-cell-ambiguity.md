# Permanent one-error ambiguity in the elementary singleton census

The [143 public singleton histories](https://github.com/eliottcassidy2000/math/blob/9a9439772f1a6955fa51366bc7ca0e676d6e2313/research/gauss-all-elementary-rules-exact-singleton-orbit-quotient.md) are distinguishable without errors. They are not all distinguishable if **one physical space-time cell can be wrong**, even with unlimited time and access to every cell once. The exact permanent conflict graph has **27 pairs**. Its largest pairwise one-error-correctable subcatalog has **129 histories**, and the finest jointly decodable partition of the full catalog has **128 classes**. These are results about observing the public singleton diagrams, not about arbitrary seeds or stationary center prediction.

## Distance and a finite certificate

A pair conflicts iff its full diagrams differ at one or two cells: exactly in that case the two radius-one Hamming balls intersect. If a background differs at a tick, it supplies arbitrarily many physical cells, not merely duplicate readings of one physical cell. For the finite certificate take all cone cells through tick six and three named exterior cells per tick. At tick five 39 pairs are still at distance at most two; at tick six only 27 remain. The other 12 all separate at the sixth tick.

Every survivor shares the same entire row by tick two or three, after which the rules agree along an explicitly certified common orbit. To certify it, trim each common row to its nonbackground span and save the background bit. Along consecutive common rows this shape repeats by tick four. Its movement is the same for both rules because both absolute rows agreed at each update of the loop. Translation invariance then proves they stay identical forever. Thus the 27 distances are permanent, not a late-time sampling guess.

The graph consists of 121 isolated vertices and seven nontrivial components of sizes 4,2,2,7,2,3,2. The 7-component has independence number two; each other component is complete. This yields 129 independent vertices. For arbitrary grouping, every conflicting edge must receive the same label, so every connected component must be merged; conversely different components are separable at tick six. This gives 128 group labels. Adaptive querying cannot distinguish a pair with a common corrupted full diagram, regardless of when it queries its cells.

## Exact replay

The printed edge list records rule representatives, full distance, agreement-start tick and repeat tick. The complete orbit quotient itself uses the published four-tick certificate; the replay verifies what happens to its distinct histories under one bad cell.

```js
function tracks(H){
 const a=[];
 for(let rule=0;rule<256;rule++){
 let x=[1],bg=0,rec=[];
 for(let t=0;t<=H;t++){
   rec.push([bg,...x]);
   const z=(i)=>i<0||i>=x.length?bg:x[i];
   let y=[];for(let j=-1;j<=x.length;j++)y.push(rule>>(4*z(j-1)+2*z(j)+z(j+1))&1);
   bg=rule>>(7*bg)&1;x=y;
 }
 a.push(rec);
 }
 return a;
}

function canonical(row,t){const [bg,...x]=row,l=x.findIndex(v=>v!==bg),r=x.findLastIndex(v=>v!==bg);return l<0?[bg,"",0]:[bg,x.slice(l,r+1).join(""),l-t];}
function trackProof(){
const A=tracks(12);
const classes=[...new Map(A.map((a,j)=>[JSON.stringify(a.slice(0,5)),j])).values()];
const E=[], dropped=[];let earlier=0;const ds=[];
function dist(u,v,h){let d=0;for(let t=1;t<=h;t++){const [b,...x]=A[u][t],[c,...y]=A[v][t];if(b!==c)return Infinity;for(let j=0;j<x.length;j++)d+=x[j]!==y[j];}return d;}
for(let i=0;i<classes.length;i++)for(let j=0;j<i;j++){
 const u=classes[i],v=classes[j],d=dist(u,v,6);
 if(dist(u,v,5)<=2&&d>2)dropped.push([u,v]);
 if(d>2)continue;
 const old=new Map();let merged=0,done=0;
 for(let t=1;t<=12;t++){
  if(JSON.stringify(A[u][t])!==JSON.stringify(A[v][t])){if(merged)throw Error(["separation before certificate",u,v,t]);continue;}
  const [b,s,x]=canonical(A[u][t],t),k=b+":"+s;
  if(!merged)merged=t;
  if(old.has(k)){done=t;break;}
  old.set(k,x);
 }
 if(!done)throw Error([u,v]);E.push([u,v,d,merged,done]);
}
const cc=[];let U=new Set(classes);
while(U.size){let c=[U.values().next().value];U.delete(c[0]);for(let i=0;i<c.length;i++)for(const [u,v] of E){const w=u===c[i]?v:v===c[i]?u:null;if(U.delete(w))c.push(w);}cc.push(c);}
let best=0;
for(const C of cc){let d=0;for(let mask=1;mask<1<<C.length;mask++){
 if(E.some(([u,v])=>C.includes(u)&&C.includes(v)&&(mask>>C.indexOf(u)&1)&&(mask>>C.indexOf(v)&1)))continue;
 d=Math.max(d,mask.toString(2).replace(/0/g,"").length);
}best+=d;}
if(classes.length!==143||E.length!==27||dropped.length!==12||cc.length!==128||best!==129)throw Error("census");
return {classes:classes.length,E,dropped,cc:cc.filter(c=>c.length>1),nCC:cc.length,best};
}
console.log(trackProof());
```
