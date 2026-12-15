# Fresh repair of an elliptic-quadric report bank: exact one- and two-loss costs

The [odd-field four-phase tariff](https://github.com/eliottcassidy2000/math/commit/027f7a14d163a1450ed77b2a7d1bb451b683e190) keeps every point of PG(3,q) outside an elliptic quadric Q. Every line initially has at least q−1 reports. This note distinguishes preparing enough reports in advance from patching omissions after particular reports disappear. A **fresh repair** can only query formerly omitted points of Q, not repeat a lost report.

For odd q, one lost outside point costs exactly q(q−1)/2 fresh reports. For two lost outside points, let L be their joining line. In the secant case let d be the order of the ratio of the two parameters on L measured from its two quadric endpoints (interchanging the endpoints only inverts the ratio). In the exterior case identify the anisotropic two-space for L with F_(q²), write the two chosen representatives z,z', and let d be the order of (z/bar(z))/(z'/bar(z')). It is unchanged by rescaling the representatives, and swapping the two isotropic directions over the quadratic extension only inverts it. The exact two-loss costs are:
```
L tangent                 q(q−1)/2 + 1
L secant, d odd           q(q−1)/2 + 1
L secant, d even          (q²+3)/2
L exterior, d odd         q(q−1)/2
L exterior, d even        (q²−1)/2.
```
For q=3 this gives one-loss cost 3 and two-loss costs 4, 4, 6 for exterior, tangent, secant respectively. This is about the universal projective bank, not a claim that these directions can all be physically queried in the prime tape.

## Convert line deficits to two matchings

For a nonsingular outside point P, the reflection v↦v−B(v,P)P/Q(P) permutes the quadric points, where B is the polar form with B(P,P)=2Q(P). On the quadric it exchanges the endpoints of each secant through P and fixes the tangent points. The tangent points lie on its polar plane and form a conic of q+1 points: the plane is a nondegenerate ternary quadratic space, which splits off a hyperbolic plane and has q affine conic points plus the point at infinity. Thus there are q(q−1)/2 disjoint secant pairs on Q, each requiring one replacement after losing P, proving the single-loss price.

After losing two reports P,P', every line besides L contains at most one lost report. Only secants can then have a deficit, of one. On L, all its quadric points must be added: if L has f omitted points, deleting two reports leaves q−1−f reports. This forces its f=0,1,2 quadric points. The rest of the problem is a minimum vertex cover in the union of the two reflection matchings, after removing the forced vertices and all incident edges. The reflections both preserve L and its quadric points, so no edge connects a forced point to an unforced one. A surviving component is a path or even alternating cycle. With o the number of odd path components, including isolated vertices, the exact cover size is (q²+1+f−o)/2.

## Count the odd paths by the reflection product

On any even alternating orbit the number of vertices is even. On an odd cyclic orbit of the reflection product that is preserved by either reflection, each involution reverses the orbit, fixes one point, and their matching union is an odd path (size one is allowed). If a product orbit is not preserved by the reflection it is paired with a different orbit of the same size, giving an even component. In particular the number of these odd paths is the number of fixed points of either involution on the odd-sized product orbits.

- **Secant L:** its span is a hyperbolic plane. Use its two isotropic basis vectors as the first two coordinates and write the orthogonal anisotropic plane as F_(q²). After removing both forced quadric endpoints, quadric points are parameterized by z in F_(q²)^×. For an outside point represented by (1,a,0) in these coordinates, the reflection sends z to a fixed nonzero constant proportional to a times 1/bar(z), obtained by swapping the first two coordinates with inverse scales and then rescaling the affine first coordinate to 1. The two reflections' product is multiplication by a/b or its inverse. Every surviving product orbit has size d. When d is odd, the fixed norm equation has q+1 solutions, giving o=q+1. When d is even, o=0.
- **Exterior L:** its span is anisotropic; its orthogonal plane is hyperbolic. Two quadric endpoints of that orthogonal plane are fixed by both reflections and isolated. On the remaining q²−1 quadric points, parameterized by nonzero z in the anisotropic plane, the reflection is z↦−(P/bar(P))bar(z). The product is the stated norm-one multiplier, so every nonzero orbit has size d. When d is odd, the reflection fixes the q−1 nonzero points on its +1 eigenline, giving o=q+1 with the two isolated endpoints. When d is even, only the two isolated vertices contribute.
- **Tangent L:** fix its forced quadric point e; complete e to a hyperbolic basis, then split its orthogonal anisotropic complement into the tangent-line direction w and its perpendicular. On the affine quadric chart each outside point on L has form w plus a multiple of e. The two reflections preserve the second affine coordinate, and on each first-coordinate row are x↦a−x and x↦b−x with a≠b (the polar formula gives this directly after normalizing the hyperbolic partner coordinate to one). Their product translates by a−b. Each row has exactly one fixed point of either reflection, one stable coset of the additive subgroup generated by a−b, and one odd path. Thus o=q, including when q is not prime.

Archive reads: [Paley exchange trees](https://github.com/eliottcassidy2000/math/commit/e00527c) motivate distinguishing count of reports from count of ways to make them; [marked tetrahedral repair](https://github.com/eliottcassidy2000/math/blob/bfcd47a19e9ba712bb37efe30e1ea91d3962f7a0/research/tetrahedral-all-lie-adaptive-lower-three-candidates.md) separates new views from revisiting the original observation; [the affine-polar erasure census](https://github.com/eliottcassidy2000/math/blob/f895edcab2b0bf602dd021268d4dd5a5a88beb9a/05-knowledge/results/binary-gap-parity-minimum-eight-directions-escape.md) shows why one marked root geometry matters to the repair model.

## Finite replay

The following yields histograms by exterior, tangent and secant joining line, respectively. For q=5 they are {10:1950,12:2925}, {11:1560}, {14:1950}; for q=7, {24:34300}, {22:8400}, {22:7350,26:11025}. The formula above applies over arbitrary odd finite fields; the replay below uses prime fields.

```js
function census(q){
 const mod=x=>(x%q+q)%q,a=Array.from({length:q},(_,i)=>i).find(i=>i&&!Array.from({length:q},(_,j)=>j).some(j=>mod(j*j)===i));
 const iv=Array.from({length:q},(_,i)=>Array.from({length:q},(_,j)=>j).find(j=>mod(i*j)===1));
 const Q=v=>mod(v[0]*v[1]-v[2]*v[2]+a*v[3]*v[3]);
 const B=(v,w)=>mod(v[0]*w[1]+v[1]*w[0]-2*v[2]*w[2]+2*a*v[3]*w[3]);
 const norm=v=>{const x=v.find(s=>s);return v.map(y=>mod(y*iv[x])).join(",");};
 const add=(v,w,t)=>v.map((x,i)=>mod(x+t*w[i]));
 const pts=[];
 for(let j=0;j<4;j++)for(let k=0;k<q**(3-j);k++){
  const v=[0,0,0,0];v[j]=1;let l=k;for(let m=j+1;m<4;m++){v[m]=l%q;l=Math.floor(l/q);}pts.push(v);
 }
 const cap=pts.filter(v=>!Q(v)), out=pts.filter(Q), ix=new Map(cap.map((v,i)=>[v.join(","),i]));
 const mat=out.map(p=>cap.map(v=>ix.get(norm(add(v,p,-B(v,p)*iv[Q(p)])))));
 const hist=[{}, {},{}];
 for(const m of mat)if(m.filter((w,v)=>v<w).length!==q*(q-1)/2)throw Error("one erasure");
 for(let i=0;i<out.length;i++)for(let j=0;j<i;j++){
  const p=out[i],z=out[j], forced=[];
  for(let t=0;t<q;t++){const v=add(p,z,t);if(!Q(v))forced.push(ix.get(norm(v)));}
  const keep=new Set(forced),visit=new Set(keep); let cost=forced.length;
  for(let k=0;k<cap.length;k++)if(!visit.has(k)){
   let count=0,t=[k];visit.add(k);
   for(let n=0;n<t.length;n++){const v=t[n];count++;
    for(const w of [mat[i][v],mat[j][v]])if(!visit.has(w)){visit.add(w);t.push(w);}}
   cost+=Math.floor(count/2);
  }
  const h=hist[forced.length];h[cost]=(h[cost]??0)+1;
 }
 return hist;
}
for(const q of [3,5,7])console.log(q,census(q));
```
