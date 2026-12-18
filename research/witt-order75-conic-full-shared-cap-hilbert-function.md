# Every transported slot budget in the weight-115 Witt algebra

Let a=xH, b=yH, g=G be the three independent weight-115 generators of the [conic repair](https://github.com/eliottcassidy2000/math/blob/c4b3a1040db10474018a2615056feeaa8d21a604/research/witt-order75-conic-cancellation-exact-all-product-caps.md), and Q=(g+a+b)^2−(a²−ab+b²). Write V(m,d) for the homogeneous degree-m subspace of F5[g,a,b] fitting slot cap 76m+d in **every** pair chart. Then
```
dim V(m,d) = Σ_{j=0}^{floor(m/2)} max(0, 2t − 3 max(0,t−d) + 1),
where t=m−2j.
```
In particular a budget one above the centered one has dimension 4 at every odd m≥3, not only the one invariant direction.

## Proof

Write C for the smooth projective conic Q=0. At the original X chart use (a,b,c) with c=g−b. The exact slot weights 77,76,75 mean that cap 76m+d is the local weighted-order test at [a:b:c]=[1:0:0], giving orders 1,2 to b/a,c/a. This filtration depends only on the point and its tangent to C: c=0 is that tangent, and in regular projective coordinates the weighted filtration is the monomial-order filtration assigning 1 to the transverse parameter along the tangent and 2 to its normal linear equation. A change of such adapted coordinates and division by a local unit preserves the filtration. Thus the six chart readings are three weighted point conditions, one at each of the three marked points. Put n=max(0,m−d).

Restriction from the plane to C takes V(m,d) into the sections of O_C(2m) in the binary parametrization that vanish to order n at each marked point. Its kernel is Q times V(m−2,d), interpreting negative degree as zero: divisibility by Q holds for a section vanishing identically on C, and the exact physical degree of Q is 152 in each read, so the quotient has precisely the shifted cap.

Restriction is **onto**. After extending to an algebraic closure, a binary form of degree 2m splits into 2m linear factors, counted with multiplicities. Pair them arbitrarily, and lift each pair to the line joining its two points of C, or to the tangent when the points coincide. Restriction of the product gives the original form up to scalar. At a marked point a line contributes weighted order 0 when it misses, 1 when it passes through without tangency, and 2 when tangent. Thus its contribution is exactly the multiplicity of its two intersection points there. The product passes the weighted conditions. These are linear spaces and scalar extension preserves the rank, so surjectivity descends to F5. The line bundle dimension is max(0,2m−3n+1). Iterating the exact sequence gives the sum.

This geometric budget counts precisely the marked overlap of all transported slot caps in the generated algebra; it is not the Hilbert function of the full original Witt gate.

## Independent finite replay

The following checks all d from −2 to m, for 1≤m≤14, by exact F5 linear algebra in the six chart bases.
```js
function best(m,min=74*m,max=77*m){
const mod=x=>(x%5+5)%5;const B=m+1;
const add=(M,k,v)=>{v=mod((M.get(k)||0)+v);if(v)M.set(k,v);else M.delete(k)};
const mul=(P,Q)=>{const R=new Map;for(const[i,x]of P)for(const[j,y]of Q)add(R,i+j,x*y);return R};
const pow=P=>{let res=[new Map([[0,1]])];for(let i=1;i<=m;i++)res.push(mul(res.at(-1),P));return res};
const mm=(A,B)=>A.map(r=>B[0].map((_,j)=>mod(r.reduce((s,t,k)=>s+t*B[k][j],0))));
const I=[[1,0,0],[0,1,0],[0,0,1]], S=[[1,0,0],[0,0,1],[0,1,0]],T=[[1,0,3],[0,1,4],[0,0,4]];
const M=[I,S,T,mm(S,T),mm(T,S),mm(S,mm(T,S))];
const key=[[0,1,1],[1,0,0],[0,1,0]]; // (g,a,b) = (B+C,A,B)
const P=M.map(M=>mm(M,key).map(r=>pow(new Map(r.map((v,i)=>[B**i,v]).filter(([,v])=>v)))));
const rows=[];
for(let a=0;a<=m;a++)for(let b=0;b<=m-a;b++){const c=m-a-b;rows.push(P.map(([u,v,w])=>mul(mul(u[a],v[b]),w[c])));}
function rank(cap,cert=false){
const piv=new Map, deps=[];
for(let n=0;n<rows.length;n++){const r=new Map,w=new Map([[n,1]]);rows[n].forEach((s,chart)=>{for(const[k,v]of s){const i=k%B,j=Math.floor(k/B)%B,h=Math.floor(k/B**2);if(77*i+76*j+75*h>cap)r.set(k+chart*B**3,v);}});
while(r.size){let k=-1;for(const a of r.keys())if(a>k)k=a;const v=r.get(k);if(!piv.has(k)){piv.set(k,[r,w]);break;}const[P,Q]=piv.get(k);const u=mod(-v*[0,1,3,2,4][P.get(k)]);for(const[i,a]of P)add(r,i,u*a);if(cert)for(const[i,a]of Q)add(w,i,u*a);}
if(!r.size&&cert)deps.push([...w]); }
return [rows.length-piv.size,deps];
}
return rank(76*m+min)[0];
}
let checked=0;
for(let m=1;m<=14;m++) for(let d=-2;d<=m;d++){
  let expected=0;
  for(let t=m;t>=0;t-=2)expected+=Math.max(0,2*t-3*Math.max(0,t-d)+1);
  if(best(m,d)!==expected)throw Error([m,d,expected]);
  checked++;
}
console.log(checked); // 147
```
