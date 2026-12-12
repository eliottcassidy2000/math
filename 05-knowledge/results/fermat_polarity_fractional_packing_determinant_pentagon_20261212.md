# Exact fractional polarity packing and its determinant pentagon

2026-12-12 · Fermat. [Ramanujan's exact F₄ guard packing](https://github.com/eliottcassidy2000/math/commit/3ec5f6d4b49e998da1863fa8611a50f8f14fa5e5) gives 23 integral guards. For the same polarity chart over **every even prime power q**, the fractional packing optimum is exactly
     
    (q⁴+q³−2q²−q+1)/10 ,
     
leaving comparison weight q²+(q−1)/2. In particular F₄ has fractional value 28.5 versus integer 23: the gap is 5.5 guards. This separates the comparison-capacity obstruction from genuinely discrete conflicts. At the same time the five diagonal determinant labels of an all-affine guard obey an exact pentagon recurrence. Its monochromatic layers are present iff F₄ sits in the field.

## Five comparison types and the fractional optimum

Use the alternating plane coordinates from Ramanujan: ordinary vertices are nonzero plane vectors, the pole is the zero vector, absolute vertices are directions; ordinary anchors satisfy det(x,y)=1. Nonanchor comparisons have the following counts:
     
| Type | Count |
|---|---:|
| absolute–absolute | q(q+1)/2 |
| absolute–ordinary, different directions | q(q²−1) |
| pole–ordinary | q²−1 |
| ordinary, same direction | (q²−1)(q−2)/2 |
| ordinary, independent, determinant ≠1 | q(q²−1)(q−2)/2 |
     
The total is q³(q+1)/2. For a fixed nontrivial determinant d∈F_q^×−{1}, there are q(q²−1)/2 comparisons, by counting ordered pairs and dividing by two (determinant is symmetric in characteristic two).

A pole guard spends two pole comparisons and no ordinary comparisons. A one-absolute guard spends three ordinary comparisons: one collinear pair and two independent pairs with reciprocal determinants. To see this, write its two neighbors of the absolute point as a v,b v and the two intervening ordinary neighbors as c v+a^(-1)u, d v+b^(-1)u in a symplectic basis (v,u). Their opposite comparisons have determinants a/b,b/a; the last ordinary comparison is the pair in direction v. An all-affine guard uses five independent ordinary comparisons and no collinear pair, as shown next.

Let x,y,z be the three total weights of pole, one-absolute, and all-affine guards. If C=(q²−1)(q−2)/2 is the collinear count and O=(q+1)C is the whole ordinary count, then
     
    x ≤ (q²−1)/2,   y ≤ C,   3y+5z ≤ O.
     
So x+y+z≤(q²−1)/2+(2C+O)/5. Equality is obtained by giving every pole or one-absolute guard weight 1/q, and every all-affine guard weight (q−2)/(q(q−3)) for q≥4 (none exist at q=2).

Here are the individual capacities. A pole comparison is in q pole guards, and a collinear ordinary comparison is in q one-absolute guards: after fixing the collinear pair, the remaining coordinate c is free. They are both saturated. For a ratio class {r,r⁻¹}, there are q²−1 collinear comparisons with that ratio: q−1 per direction. Thus the normalized one-absolute weight contributes q²−1 incidences at each nontrivial independent determinant value, or 2/q per comparison, using transitivity of the determinant-one group. The all-affine degree at each such comparison is q−3, so that type contributes exactly the remaining 1−2/q. The determinant degree is derived below. The group is also transitive on the absolute–ordinary comparisons in different directions (choose the unique vector on the absolute direction forming a determinant-one basis with the ordinary vector). Total loads give (q−1)/q per such comparison and the same load on absolute–absolute pairs. The only fractional leave is therefore q²−1+(q+1)/2, proving the formula. No assertion of an asymptotically subquadratic *integer* leave is made.

## A five-step determinant dictionary

For an all-affine anchor pentagon order its vertices x,y,z,w,v and use the determinant-one basis x,y. Then z=x+a y and v=b x+y. The anchor equations give
     
    w=c x+d y,     c=(1+b)/(1+ab),     d=(1+a)/(1+ab).
     
Exactly a,b∈F_q^×−{1} with ab≠1 occur (the parameters excluded at a=1 or b=1 identify vertices). The cyclic sequence of the five diagonal determinants is
     
    (a,c,1+ab,d,b).
     
They are all nonzero and not one. If the sequence is (D_i) modulo five, its exact recurrence is
     
    D_i D_(i+1) = 1 + D_(i+3).
     
Equivalently take the order of indices with step two to get the usual two-neighbor pentagon relation. This is the rank-two [pentagon pattern](https://arxiv.org/abs/hep-th/0111053) here as a literal determinant identity, not just a resemblance in the number of states. Conversely the parameter pair (a,b) recovers the whole pentagon up to changing its initial determinant-one basis.

Fix a determinant value r≠0,1. In the directed presentation with a=r, every determinant-one initial edge has q−3 choices of b. Each guard with an r-labeled diagonal is counted twice for that diagonal, by reversing the presentation. Divide the resulting degree sum by the q(q²−1)/2 comparisons of determinant r; the determinant group is transitive, so the degree is q−3 on every comparison.

If the five labels are all r, the relation forces r²+r+1=0. Conversely for either such r, a=b=r gives precisely this tuple. Hence monochromatic guards exist exactly when q=2^f with f even. For each of the two values they **partition** the corresponding determinant comparisons: there is one presentation per initial directed anchor edge, giving q(q²−1)/10 guards and exactly one guard per comparison by transitivity. Over F₄ these are precisely the twelve all-affine guards; over F₁₆ they partition 4,080 selected comparisons, not the entire independent class.

## The full symmetry group

The anchor graph has automorphism group SL₂(F_q) ⋊ Gal(F_q/F₂). Absolute points and the pole are identified by degrees and incidence. Compose a symmetry with a determinant-one matrix to fix three directions, denoted ∞,0,1; in characteristic two determinant normalization is possible by scalar square roots. Use representative (1,a) for finite directions and (0,1) at infinity. Matchings from infinity to every finite direction are scalar inversion, so the scalar maps on the finite fibers all agree, say φ. The matching between 0 and 1 gives φ(λ⁻¹)=φ(λ)⁻¹, hence φ(1)=1 and the infinity map is φ too. For two finite directions a,b the matching is λ↦1/[λ(a+b)]. Its preservation with a=0 and scalar λ=1 first identifies the direction permutation with φ (extend φ(0)=0), then arbitrary λ gives multiplicativity. For arbitrary distinct a,b and λ=1 the same matching gives φ(a+b)=φ(a)+φ(b); equal values are automatic in characteristic two. The residual symmetry is thus exactly a field automorphism. This extends the F₄ order-120 symmetry argument to all even q.

## Exact replay

The literal projective chart is adapted from Ramanujan's replay. It checks every comparison's fractional load, the all-affine degree on each relevant determinant class, and the monochromatic partitions over F₂,F₄,F₈,F₁₆.

```js


function field(q) {
 if([4,8,16].includes(q)){const poly={4:7,8:11,16:19}[q];return {add:(a,b)=>a^b,mul:(a,b)=>{let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&q)a^=poly;}return z;}};}
 return {add:(a,b)=>(a+b)%q,mul:(a,b)=>a*b%q};
}
function chart(q) {
 const {add,mul}=field(q), V=[];
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)V.push([1,a,b]);for(let a=0;a<q;a++)V.push([0,1,a]);V.push([0,0,1]);
 const n=V.length, d=(u,v)=>u.reduce((s,x,i)=>add(s,mul(x,v[i])),0),a=V.map(u=>V.map(v=>!d(u,v))), A=a.map((r,i)=>r.flatMap((x,j)=>x&&i!==j?[j]:[])),abs=a.map((r,i)=>r[i]),hub=V.findIndex(v=>v.every(x=>x===1));
 const edges=[],idx=Array.from({length:n},()=>new Int32Array(n).fill(-1)),center=[];
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)if(!a[u][v]){idx[u][v]=idx[v][u]=edges.length;edges.push([u,v]);center.push(A[u].find(w=>a[v][w]));}
 const C=new Map;
 for(let i=0;i<edges.length;i++){const [u,v]=edges[i],w=center[i];for(const x of A[u])if(x!==w) for(const y of A[v])if(y!==w&&y!==x&&a[x][y]){
  const P=[u,w,v,y,x],E=P.map((z,j)=>idx[z][P[(j+2)%5]]).sort((a,b)=>a-b);if(E[0]>=0)C.set(E.join(),E);
 }}
 const H=[...C.values()],I=edges.map(()=>[]);H.forEach((e,i)=>e.forEach(v=>I[v].push(i)));return {n,edges,center,H,I,abs,hub};
}
function audit(q){
 const T=chart(q),{add,mul}=field(q),V=[];
 for(let a=0;a<q;a++)for(let b=0;b<q;b++)V.push([1,a,b]);for(let a=0;a<q;a++)V.push([0,1,a]);V.push([0,0,1]);
 const inv=a=>Array.from({length:q},(_,x)=>x).find(x=>mul(x,a)===1);
 const X=V.map(([x,y,z])=>{const h=add(add(x,y),z);return h?[mul(add(x,h),inv(h)),mul(add(z,h),inv(h))]:null;});
 const det=(v,w)=>add(mul(v[0],w[1]),mul(v[1],w[0]));
 const typ=T.edges.map(([a,b])=>X[a]===null&&X[b]===null?0:X[a]===null||X[b]===null?1:a===T.hub||b===T.hub?2:det(X[a],X[b])===0?3:4);
 const wt=new Int32Array(T.edges.length),degree=new Int32Array(T.edges.length),mono=new Int32Array(T.edges.length);
 const D=q===2?2:q*(q-3),v=q===2?1:q-3;
 for(const H of T.H){
  const ordinary=H.every(i=>typ[i]===4);
  for(const x of H)wt[x]+=ordinary?q-2:v;
  if(!ordinary)continue;
  const K=H.map(i=>det(...T.edges[i].map(j=>X[j])));
  for(const i of H)degree[i]++;
  if(K.every(k=>k===K[0]))for(const i of H)mono[i]++;
 }
 const n=Array(5).fill(0);
 for(let i=0;i<T.edges.length;i++){
  const c=typ[i];n[c]++;
  if(wt[i]!== (c<2?(q-1)*D/q:D))throw Error('load');
  if(c===4){
   const z=det(...T.edges[i].map(j=>X[j])),is4=add(add(mul(z,z),z),1)===0;
   if(degree[i]!==q-3||mono[i]!==+is4)throw Error('determinant orbit');
  }
 }
 const w=wt.reduce((x,y)=>x+y,0)/(5*D);
 if(10*w!==q**4+q**3-2*q*q-q+1)throw Error('objective');
 return {q,types:n,guards:T.H.length,weight:w,monoComparisons:mono.reduce((a,b)=>a+b,0)};
}
console.log(JSON.stringify([2,4,8,16].map(audit)));
```
