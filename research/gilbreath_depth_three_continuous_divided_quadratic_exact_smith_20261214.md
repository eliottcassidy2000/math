# Exact continuous quadratic torsion after every available linear divided read

On the actual 64 depth-three fold chambers, take the saturated integral **linear** lattice (e.g. [the 25 localized doubled hats with the genuine marks](https://github.com/eliottcassidy2000/math/blob/8a1f28c1faf1cd6f57f8a937255fcfef466580c3/research/gilbreath_depth_three_integral_localized_hats_and_rescaled_face_ring_20261214.md)). Generate under multiplication and all divided reads. In transverse degree two, intersect the result with the ordinary **continuous** integral piecewise polynomials. The remaining quotient is
```
(Z/2)^88 ⊕ (Z/4)^29.
```
Before divided reads, the quotient is (Z/2)^93 ⊕ (Z/4)^31. This answers a different question from [the four rational jump modes](https://github.com/eliottcassidy2000/math/blob/9923c1feacd5ca5807ca818686f9910fa43805e9/research/gilbreath_depth_three_rational_quadratic_facet_defect_four_modes_20261214.md) in the entire repaired-facet algebra. It does not determine its integral discontinuous directions or higher-degree divided closure.

## Why this is the exact lattice to compute

Use A for the full continuous integral fan algebra and R=Z[x,y,z] for the diagonal variables. The saturated repaired linear lattice is R_1+2A_1, and the ordinary quadratic lattice is R_2+2R_1A_1+4A_2. Homogeneous generation implies the only possible new degree-two elements are divided read at 2 of degree-one marks. The divided read of a sum differs from the sum of divided reads by an ordinary product, and the divided read of a diagonal mark is diagonal. Modulo the ordinary quadratic lattice, all new candidates are therefore the additive map
```
h ↦ δ₂(2h) = ψ₂(h)−2h²,   h∈A₁.
```
Products are continuous. For two neighboring cones the jump of h is a scalar multiple of the primitive normal l. Thus ψ₂(h) is continuous across their wall iff the scalar is zero or ψ₂(l) vanishes on that wall. In the transverse raw coordinates,
```
ψ₂(x,y,z) = (x²,(x+y)²−x²,(x+y+z)²−(x+y)²).
```
Test ψ₂(l) at the two primitive wall rays and their sum; this decides whether this quadratic is zero on the wall. This detects 48 active walls. Across these, impose equality of the two local linear forms for h; it suffices to impose one nonzero coefficient equation because the two forms agree already along the two common rays. This gives a rank-24 integer relation matrix on 34 ray values; elimination uses 24 unit pivots with no remaining relations, so the kernel has an **integral** basis of ten compatible h. Add just those ten divided vectors to the ordinary lattice to calculate the exact continuous intersection.

The hats are integral because the cones are unimodular, so the 34 square monomials and 96 adjacent-ray products form a basis of A₂. A degree-two coefficient indexed by an adjacent pair is evaluation at the sum of the two ray vectors minus evaluation at each separately. The index computation can be carried out entirely mod 4 since 4A₂ is already present. After eliminating odd unit pivots, divide the residual even entries by 2 and count their rank mod 2. The counts (unit factors, 2 factors, 4 factors) are (6,93,31) before the reads and (13,88,29) after them. This gives the displayed quotient, with no possible odd-primary torsion in this continuous calculation.

## Replay

```js

const ax=[[1,0,0],[0,1,0],[0,0,1]];
const pos=[[1,1,1], [0,1,1],[0,1,2],[1,0,1],[1,1,0],[2,1,0],...ax];
const rays=[...new Map(pos.flatMap(v=>Array.from({length:8},(_,s)=>v.map((x,i)=>(s>>i&1)?-x:x))).map(v=>[v.join(),v])).values()];


const bound=[[[0,1,0],[0,1,1],[0,1,2],[0,0,1]],[[1,0,0],[1,0,1],[0,0,1]],[[1,0,0],[2,1,0],[1,1,0],[0,1,0]]];
const plus=(x,y)=>x.map((z,i)=>z+y[i]), dot=(x,y)=>x.reduce((z,a,i)=>z+a*y[i],0), cross=(x,y)=>[x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]];
const ps=([x,y,z])=>[x*x,(x+y)**2-x*x,(x+y+z)**2-(x+y)**2];
const ix=new Map(rays.map((r,i)=>[r.join(),i]));const C=[],E=new Map();
function pair(i,j){return [Math.min(i,j),Math.max(i,j)].join();}
for(let s=0;s<8;s++){const sign=v=>v.map((x,i)=>(s>>i&1)?-x:x),v0=sign([1,1,1]);for(const w of bound)for(let j=1;j<w.length;j++){
 const v=[v0,sign(w[j-1]),sign(w[j])],edgeIds=v.map(x=>ix.get(x.join()));
 const crossed=[cross(v[1],v[2]),cross(v[2],v[0]),cross(v[0],v[1])],D=dot(v[0],crossed[0]),L=crossed.map(x=>x.map(y=>y*D));
 const k=C.length;C.push({v,i:edgeIds,L});for(let t=0;t<3;t++){const key=pair(edgeIds[(t+1)%3],edgeIds[(t+2)%3]);if(!E.has(key))E.set(key,[]);E.get(key).push(k);}
}}
const con=(c,j)=>c.L.reduce((r,x,i)=>{r[c.i[i]]+=x[j];return r;},Array(34).fill(0));
const matrix=[];let active=0;
for(const [k,[a,b]] of E){const [j,l]=k.split(",").map(Number),u=rays[j],v=rays[l],normal=cross(u,v);if(![u,v,plus(u,v)].some(w=>dot(normal,ps(w))))continue;
 active++;
 for(let j=0;j<3;j++){const w=con(C[a],j).map((z,i)=>z-con(C[b],j)[i]);if(w.some(Boolean)){matrix.push(w);break;}}
}
let pivot=[], rr=0;for(let i=0;i<34;i++){let j=matrix.findIndex((r,k)=>k>=rr&&Math.abs(r[i])===1);if(j<0)continue;[matrix[rr],matrix[j]]=[matrix[j],matrix[rr]];if(matrix[rr][i]===-1)matrix[rr]=matrix[rr].map(x=>-x);
 for(let k=0;k<matrix.length;k++)if(k!==rr&&matrix[k][i]){let d=matrix[k][i];matrix[k]=matrix[k].map((x,m)=>x-d*matrix[rr][m]);}
 pivot.push(i);rr++;}
if(matrix.slice(rr).some(x=>x.some(Boolean)))throw Error("non-unit pivot remainder");
const ker=[];for(let i=0;i<34;i++)if(!pivot.includes(i)){let v=Array(34).fill(0);v[i]=1;for(let j=0;j<rr;j++)v[pivot[j]]=-matrix[j][i];ker.push(v);}
const S=rays.map((_,j)=>pair(j,j)).concat([...E.keys()]);const ix2=new Map(S.map((u,i)=>[u,i]));
const prod=[];for(let i=0;i<3;i++)for(let j=i;j<3;j++)prod.push(S.map(s=>{let [a,b]=s.split(",").map(Number);return rays[a][i]*rays[b][j]+(a===b?0:rays[b][i]*rays[a][j]);}));
for(let i=0;i<34;i++)for(let j=0;j<3;j++)prod.push(S.map(s=>{let [a,b]=s.split(",").map(Number);return a===b? (a===i?2*rays[i][j]:0):a===i?2*rays[b][j]:b===i?2*rays[a][j]:0;}));
for(const h of ker){const row=Array.from({length:130});
 const put=(i,x)=>{if(row[i]!==undefined&&row[i]!==x)throw Error("discontinuous");row[i]=x;};
 for(const c of C){const l=[0,1,2].map(j=>dot(h,con(c,j))),f=x=>dot(l,ps(x))-2*dot(l,x)**2;
  for(let i=0;i<3;i++){put(ix2.get(pair(c.i[i],c.i[i])),f(c.v[i]));for(let j=i+1;j<3;j++)put(ix2.get(pair(c.i[i],c.i[j])),f(plus(c.v[i],c.v[j]))-f(c.v[i])-f(c.v[j]));}}
 prod.push(row);
}
function smith4(M){
 let a=M.map(r=>r.map(x=>x&3)),nd=a[0].length,k=0;
 for(let j=0;j<nd;j++){
  let i=a.findIndex((r,c)=>c>=k&&r[j]&1);if(i<0)continue;
  [a[i],a[k]]=[a[k],a[i]];if(a[k][j]===3)a[k]=a[k].map(v=>3*v&3);
  for(let s=0;s<a.length;s++)if(s!==k&&a[s][j]){let v=a[s][j];a[s]=a[s].map((z,i)=>z-v*a[k][i]&3);}
  k++;
 }
 let z=[];for(let r of a.slice(k)){if(r.some(x=>x&1))throw Error("odd");let v=r.reduce((b,x,i)=>b|BigInt(x>>1)<<BigInt(i),0n);while(v){let j=v.toString(2).length-1;if(z[j]===undefined){z[j]=v;break;}v^=z[j];}}
 let j=z.filter(x=>x!==undefined).length;
 return {ones:k,twos:j,fours:nd-k-j};
}

let before=smith4(prod.slice(0,-ker.length)),after=smith4(prod);
if(active!==48||rr!==24||ker.length!==10||JSON.stringify(before)!=='{"ones":6,"twos":93,"fours":31}'||JSON.stringify(after)!=='{"ones":13,"twos":88,"fours":29}')throw Error("replay");
console.log({before,after});
```
