# The fifth-power six-type tournament deck, and the next six-site deck

This resolves the typed request after [the five-site formula](https://github.com/eliottcassidy2000/each-problem/commit/d0805dd044e54e71a1334292dc6168d4a971d1c1). Canonical masks below encode arcs i→j for i<j as bits in lexicographic pair order, least significant bit first, and minimize the unsigned integer over all vertex relabelings.

For an unordered triple of distinct directed triangles with five vertices of union, let A,B,C denote the following types respectively:
- Pair intersection sizes 2,1,1 and no triple intersection. The third triangle includes the opposite endpoints of the diamond formed by the two sharing an edge.
- Pair intersection sizes 2,2,1 and one common vertex. One central triangle shares distinct edges with the two others.
- Pair intersection sizes 2,2,2 and two common vertices. All three triangles share the same edge.

These exhaust the possibilities. There must be at least one shared edge by the pigeonhole principle on the nine visits to five sites (equivalently, sum of pair intersections is 4 plus the triple-intersection size). Neither pair of distinct triangles can share three vertices. The alternatives also follow by looking at the two vertices of the original diamond used by the third triangle. The fourth type “three disjoint centers” would require at least six sites.

Exactly six of the twelve isomorphism classes carry positive weight:

|Canonical mask|Sorted outdegrees|A|B|C|Ordered weight 6(A+2B+4C)|
|---:|---|---:|---:|---:|---:|
|8|1,1,2,3,3|0|0|1|24|
|10|1,1,2,3,3|0|1|0|12|
|12|1,2,2,2,3|0|4|0|48|
|40|1,2,2,2,3|3|0|1|42|
|41|1,2,2,2,3|2|2|0|36|
|76|2,2,2,2,2|5|5|0|90|

The zero masks are 0,2,4,5,9,11. The mask, not just the score sequence, matters. The labels contribute exactly 1,024 tournaments across these twelve classes, verified by enumerating every mask and every relabeling. For each class the triangle collection is literal and the weights are exact.

## Precise link to weighted opposite diamonds

The type-A count is exactly J in [the opposite-diamond ledger](https://github.com/eliottcassidy2000/math/commit/d8a40652d5c6c9ba8929ea37940e7a7bfa0adb17). The type-B count is Σ_τ Σ_(e<f in τ)(h_e−1)(h_f−1). The two outer completions are necessarily distinct: a vertex completing two adjacent edges of a directed triangle would need both directions to their shared vertex. The central triangle in a type-B triple is unique. Type C is Σ_e binom(h_e,3). Thus the order-five physical layer splits as

    6J + 12 Σ_τ Σ_(e<f in τ)(h_e−1)(h_f−1) + 24 Σ_e binom(h_e,3).

With matched edge and row-degree histograms the last two terms agree, so the fifth-power difference is exactly 6ΔJ for ordered disjoint triples, or 9ΔJ for the ninth-trace correction. The order-13 fifth-power witness need not contradict a negative search requiring those stronger histograms.

## The three known pairs

Using the pinned connection sets in the replay, the order-13 full deck difference in increasing canonical-mask order is

    [-13, 0, -13, 26, -26, -13, 78, 0, 13, 39, -117, 26],

so the six nonzero-weight types contribute 702 in total. At order 15 and order 33 the **entire induced five-vertex deck** ties, not merely the weighted sum.

The six-site deck then separates both. The order-15 pair differs on 25 six-vertex classes and its six-site weighted sum differs by −180. The order-33 pair differs on 23 six-vertex classes, but only 9 of those classes carry any weight for the connected triple ledger. Their mask, deck difference, positive local weight are (80,33,18), (81,−33,30), (83,66,12), (144,−33,72), (146,33,84), (147,−33,30), (149,33,84), (154,−33,84), (176,33,18). Their weighted sum is +396. The sixth coefficient in the ordered disjoint-lift polynomial has the opposite sign, from (-1)^(9−6), as expected. These are exact induced-subboard counts, not histograms of triangle intersections without names.

Fresh archive lenses: [simplicial face counts](https://github.com/eliottcassidy2000/math/commit/011ddbff5f470213469a5727a759eb7c7680b391) count face types rather than raw order, [the separate zero-mode register](https://github.com/eliottcassidy2000/math/commit/ef15f82a6575f8c2ad51d8022699ca2365f4b06c) is an analogy for matching a whole lower layer, and [Paley's finite cycle cascade](https://github.com/eliottcassidy2000/math/commit/9e5fa8778d7f8ad44c83033756be37007c607cf4) similarly distinguishes cycles by named local geometry.

```javascript
console.log((()=>{
const n=5,P=[];function rec(p){if(p.length===n){P.push(p);return;}for(let i=0;i<n;i++)if(!p.includes(i))rec([...p,i]);}rec([]);
let m=new Map();
for(let z=0;z<1024;z++){
let A=Array.from({length:n},()=>new Int8Array(n)),b=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[i][j]=z>>b++&1;A[j][i]=1-A[i][j];}
let can=1024;for(let p of P){let w=0,s=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)w|=A[p[i]][p[j]]<<s++;can=Math.min(can,w);}
let item=m.get(can);if(item){item.mult++;continue;}
const T=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if(A[i][j]===A[j][k]&&A[i][j]===A[k][i])T.push((1<<i)|(1<<j)|(1<<k));
let C=[0,0,0];for(let i=0;i<T.length;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++)if((T[i]|T[j]|T[k])===31){let q=T[i]&T[j]&T[k];C[q?(q&(q-1)?2:1):0]++;}
m.set(can,{can,mult:1,score:A.map(row=>row.reduce((x,y)=>x+y,0)).sort().join(""),c:T.length,shapes:C,F:6*(C[0]+2*C[1]+4*C[2])});
}return [...m.values()].sort((a,b)=>a.can-b.can);})());
console.log((()=>{
const P=[];function rec(p){if(p.length===5){P.push(p);return;}for(let i=0;i<5;i++)if(!p.includes(i))rec([...p,i]);}rec([]);const bit=(i,j)=>{if(i>j)[i,j]=[j,i];return i*(9-i)/2+(j-i-1);};
const canon=Int16Array.from({length:1024},(_,m)=>{let best=1024;for(const p of P){let r=0,b=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)r|=(((m>>bit(p[i],p[j]))&1)^(p[i]>p[j]?1:0))<<b++;best=Math.min(best,r);}return best;});
return [[13,[2,3,7,8,9,12],[1,2,4,7,8,10]],[15,[1,5,6,7,11,12,13],[1,6,7,10,11,12,13]],[33,[1,2,3,4,5,6,10,11,12,13,14,15,16,24,25,26],[2,3,4,11,12,13,14,15,16,23,24,25,26,27,28,32]]].map(([n,S,T])=>{
const f=s=>{const d=new Set(s),H=Array(1024).fill(0);
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++)for(let e=c+1;e<n;e++)for(let f=e+1;f<n;f++){
let L=[a,b,c,e,f],mask=0,k=0;for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)mask|=+d.has(L[j]-L[i])<<k++;H[canon[mask]]++;}return H;};
const X=f(S),Y=f(T);return {n,delta:[0,2,4,5,8,9,10,11,12,40,41,76].map(i=>X[i]-Y[i]),weighted:[8,10,12,40,41,76].reduce((v,i,j)=>v+(X[i]-Y[i])*[24,12,48,42,36,90][j],0)};});
})());
console.log((()=>{
function rep(k){let K=k*(k-1)/2,P=[],a=[];function recur(p){if(p.length===k){P.push(p);return;}for(let i=0;i<k;i++)if(!p.includes(i))recur([...p,i]);}recur([]);for(let i=0,z=0;i<k;i++)for(let j=i+1;j<k;j++)a.push([i,j,z++]);let idx=Array.from({length:k},()=>new Int8Array(k));for(const [i,j,z] of a)idx[i][j]=idx[j][i]=z;
let R=new Int32Array(1<<K);R.fill(-1);for(let m=0;m<R.length;m++)if(R[m]<0)for(const p of P){let c=0;for(const [i,j,z] of a)c|=(((m>>idx[p[i]][p[j]])&1)^+(p[i]>p[j]))<<z;R[c]=m;}return [R,a];}
let [R,a]=rep(6);let list=Array.from(R).filter((x,i)=>x===i);
const f=(n,S)=>{let s=new Set(S),H=new Int32Array(R.length);function next(L,v){if(L.length===6){let m=0;for(let [i,j,z] of a)m|=+s.has(L[j]-L[i])<<z;H[R[m]]++;return;}for(let x=v;x<=n-6+L.length;x++)next([...L,x],x+1);}next([],0);return H;};
const w=m=>{let A=Array.from({length:6},()=>new Int8Array(6));for(let [i,j,z] of a){A[i][j]=m>>z&1;A[j][i]=1-A[i][j];}let T=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)for(let k=j+1;k<6;k++)if(A[i][j]===A[j][k]&&A[i][j]===A[k][i])T.push(1<<i|1<<j|1<<k);
let s=0;for(let i=0;i<T.length;i++)for(let j=0;j<i;j++)for(let k=0;k<j;k++)if((T[i]|T[j]|T[k])===63){let y=T[i]&T[j]&T[k];s+=6*(y?2:1);}return s;};
return [[15,[1,5,6,7,11,12,13],[1,6,7,10,11,12,13]],[33,[1,2,3,4,5,6,10,11,12,13,14,15,16,24,25,26],[2,3,4,11,12,13,14,15,16,23,24,25,26,27,28,32]]].map(([n,S,T])=>{let X=f(n,S),Y=f(n,T),D=list.filter(i=>X[i]!==Y[i]).map(i=>[i,X[i]-Y[i],w(i)]);return {n,num:D.length,total:D.reduce((v,[i,d,w])=>v+d*w,0),contrib:D.filter(r=>r[2])};});
})());
```
