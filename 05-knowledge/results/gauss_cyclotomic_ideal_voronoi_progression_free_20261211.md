# The kernel Voronoi cell gives progression-free sets for longer cyclotomic clocks

[The Voronoi-digit construction](https://github.com/eliottcassidy2000/math/commit/b1064bf2fa0846126f4d7a43a5655b38d167bda3) uses the Voronoi cell of the ambient cyclotomic lattice. It is effective at small cyclotomic degree. The complementary construction below uses the Voronoi cell of the **actual reduction kernel**. It is useful when the clock degree is large.

Fix an order N≥2 and put f=φ(N), O=Z[ζ_N]. For **any** ideal I of finite index Q=[O:I], not necessarily principal or prime, there is a ζ_N-invariant subset of nonzero elements of O/I with no nonconstant solution of a+b=2c and cardinality at least

    (Q / 8^f − 1) / (1 + f³ Q^(2/f) / 64).

When Q≥2·8^f this gives log size at least log Q−f log 8−2(log Q)/f−O(log(2f)). In the specific prime-field case Q=q, N | q−1, combining this with Lagrange's result gives q^(1−o(1)) under the weaker hypothesis **φ(N)=o(log q)**, not φ(N)log φ(N)=o(log q). For f comparable to a small constant times log q the displayed bound still gives a power of q. The statement concerns a scalar clock acting on an additive group, not arbitrary dense invariant sets or a proof of Roth.

## A centered census without any ambient covering-radius loss

Embed O canonically with squared norm sum_σ |σ(x)|², counting both complex conjugate embeddings. The action of ζ_N is orthogonal and preserves I. Denote by V_I the closed Voronoi cell for I at the origin, and let D=O∩(V_I/4). Then D is invariant. The cell is centrally symmetric, contains no nonzero element of I, and has volume det(I)=Q det(O).

Average the number of O-points in translates of V_I/8 over a fundamental domain of O. The average is vol(V_I/8)/det(O)=Q/8^f. In a translate attaining at least that many points, subtract one of the points from all of them. The differences are in O∩(V_I/4)=D by symmetry and convexity. Consequently |D|≥Q/8^f without any comparison of the two lattice shapes.

Reduction is injective on D because D−D⊂V_I/2. If a,b,c∈D give a midpoint relation in O/I, then a+b−2c∈I∩V_I, so the relation already holds upstairs. This is the point of using the index-Q lattice rather than placing every element into one coordinate ball sized by a norm bound.

## Number of norm shells

Every power-basis vector of O has length sqrt(f), so Hadamard gives det(O)≤f^(f/2). By the cube volume argument for I, take nonzero z∈I of length ≤sqrt(f) det(I)^(1/f)≤fQ^(1/f). For completeness, a cube of side just larger than det(I)^(1/f) has two points with nonzero difference in I, by projection to a fundamental domain. Compactness and discreteness give the non-strict inequality at the limit.

The lattice zO lies inside I. Its basis zζ_N^j has all vectors of length ||z||. Round the real basis coordinates of any point independently to neighboring integers with unbiased rounding. The expected squared error is at most f||z||²/4 since the rounding errors have mean zero and variance at most 1/4. Thus the covering radius of I is at most that of zO, bounded by f^(3/2)Q^(1/f)/2. It bounds every radius in V_I.

Therefore all integer norm squares of points in D are bounded by f³Q^(2/f)/64. Omit zero and select a largest norm shell. Its reduction is invariant, and its only midpoint relations are constant by strict convexity of the Euclidean squared norm. Pigeonholing proves the displayed bound.

In the prime field write X=log q. When f≤sqrt(X/log X), Lagrange's many-digit estimate gives loss O(sqrt(X log X)) for large X. Otherwise X/f≤sqrt(X log X), and the kernel cell gives loss O(f+sqrt(X log X)), provided q≥2·8^f. In particular the large-order regime f=o(X) is covered. No assumption on the shape or principalizability of the prime ideal is used.

## Exact replay at clock order eight

In the power basis of O=Z[ζ_8] the trace norm is four times the ordinary squared coordinate norm. Given any nonzero z in the prime kernel, its four rotated basis vectors give a covering radius at most ||z|| in ordinary coordinate units. Hence to compute D one tests integer points of length at most ||z||/4 and needs kernel vectors of length at most 2||z|| for its defining inequalities. At q=786433 this gives 3033 points in D and a shell of 272 nonzero points. The replay checks 78,296 ordered distinct midpoint pairs across the five fixtures.

```js
function replay(){
const mod=(a,p)=>(a%p+p)%p, norm=x=>x.reduce((a,b)=>a+b*b,0);
function test(q){
 let g=2;while(mod(g**2,q)**2%q!==q-1)g++;
 const W=[1,g,mod(g*g,q),mod(mod(g*g,q)*g,q)];
 const ev=x=>mod(x.reduce((s,a,i)=>s+a*W[i],0),q);
 function walk(rad,visit){
  let x=[];function gen(h){if(x.length===4){visit(x,h);return}
  for(let a=-Math.floor(Math.sqrt(rad-h));a*a<=rad-h;a++){x.push(a);gen(h+a*a);x.pop()}}
  gen(0)
 }
 let z2=Infinity;walk(4*Math.ceil(q**.25)**2,(x,h)=>{if(h&&h<z2&&!ev(x))z2=h});
 if(!Number.isFinite(z2))throw Error("kernel");
 const near=[];walk(4*z2,(x,h)=>{if(h&&!ev(x))near.push([x.slice(),h])});
 let D=new Set(),shells=new Map();
 walk(Math.floor(z2/16),(x,h)=>{
  if(!near.every(([y,k])=>8*x.reduce((s,a,i)=>s+a*y[i],0)<=k))return;
  const u=ev(x);if(D.has(u))throw Error("injectivity");D.add(u);
  if(h){if(!shells.has(h))shells.set(h,new Set());shells.get(h).add(u);}
 });
 const S=[...shells.values()].sort((a,b)=>b.size-a.size)[0]??new Set();
 let checked=0;for(const a of S){
  if(!S.has(a*g%q))throw Error("invariance");
  for(const b of S)if(a!==b){if(S.has(mod(2*a-b,q)))throw Error("AP");checked++}
 }
 if(D.size<q/8**4)throw Error("volume");
 return {q,g,z2,near:near.length,D:D.size,largest:S.size,checked}
}
return [257,1201,7489,65537,786433].map(test)
}
console.log(replay());
```
