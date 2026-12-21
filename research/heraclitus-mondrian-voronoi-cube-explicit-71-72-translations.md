# Unchanged Voronoi solids to cubes: explicit bounds of 71 and 72 translations

[Euler's finite shear construction](https://github.com/eliottcassidy2000/math/blob/6cf12f36c6b0c45a95234c44b6923652a04c9ec1/research/euler-mondrian-voronoi-cube-finite-translation-construction.md) shows that each regular lattice Voronoi solid can be cut to its equal-volume cube by translations. Here are explicit finite upper bounds, with no rechart of the physical solid: **71** translation vectors for the FCC rhombic dodecahedron and **72** for the BCC truncated octahedron. The proof uses two four-offset rectangular steps after one direct lattice wrap, and exact exclusion of zero-volume shift candidates. These bounds are not known minima or piece counts (one offset may have disconnected pieces).

## Direct box wrap: nine translations in either model

Normalize FCC to integral vectors of even coordinate sum. Its Voronoi cell P is |x_i|+|x_j|<=1 on each pair. The centered box C has side lengths (2,1,1). Reduce y and z modulo 1, then reduce x modulo 2 using the required parity of the other two shifts. This is a fundamental-domain reduction with no overlaps of interiors. On P at most one of |y|,|z| exceeds 1/2. If none does, the shift is zero; otherwise shift the exceeding coordinate by +1 or -1 to reach its interval, and shift x by +1 or -1 to reach its own. Thus the usable shifts are 0 and the eight (±1,±1,0),(±1,0,±1).

Normalize BCC to Z³ union (Z³+(1/2,1/2,1/2)). Its Voronoi cell has |x_i|<=1/2 and sum |x_i|<=3/4. The centered box C has lengths (1,1,1/2). Reduce z modulo 1/2 and then reduce x,y modulo 1 with the simultaneous half-shift forced by z. On P the shift is zero or one of the eight (±1/2,±1/2,±1/2). The two Voronoi descriptions follow from the nearest axial and diagonal neighbor bisectors; the displayed polyhedra are the classical lattice cells in these normalizations (their volumes are exactly the respective covolumes 2 and 1/2).

## Four offsets, not sixteen, for each planar rectangle step

Let t=2^(-1/3) and p=1−t. For diag(t,1/t) use U(−p)L(1)U(p/t)L(−t), where U and L are coordinate shears on the upper and lower off-diagonals. In the current chart, fold to each sheared rectangle by the integer shift of the moved coordinate. Record the four nonzero-fold indicators A,B,C,D. From the unit square coordinates (x,y), after the first fold x1=x+p y−A. The second indicator B is 1 iff y<x1, and the third C is 1 iff x<A+pB. The last D is 1 iff t(y+B+C)>=1. Thus off boundaries:
- A=B=0 forces C=D=0.
- A=0,B=1,C=0 allows either last fold.
- A=0,B=1,C=1 forces D=1 because t>1/2.
- A=1 forces B=0,C=1, and either last fold is allowed.

In original coordinates the four candidate stage increments are (−1,0),(t−1,1),(t,1),(0,−1/t). The sum of the first and third equals the second, so the six allowed words give just these four net offsets:

    (0,0), (t−1,1), (t−1,1−1/t), (2t−1,2−1/t).

For FCC apply this rectangle move to (x,y), then (x,z), retaining the same lower corner of the box as chart origin. The long side is shrunk twice and the other sides are enlarged once, giving edge 1/t. For BCC apply it to (x,z), then (y,z); the short side grows twice and the other two shrink once, giving edge t. Coordinate changes are only used to carry translate-cuts into the original box charts, as in Euler's proof.

## Exact candidate prune

A path of three moves must start in P and fall in the first, intermediate and final boxes after the corresponding cumulative moves. Pull those three boxes back and intersect their axis-aligned coordinate intervals. For a nonempty open interval box, minimize each |x_i| independently by taking its distance to zero. FCC requires each pair of minima to sum strictly below 1. In BCC first intersect each interval with [−1/2,1/2], then the sum of minima must be strictly below 3/4. These tests characterize whether *these containing boxes* intersect the interior of P; the true refined pieces can be smaller. Hence removing failed candidates is safe, but no claim is made that all retained offsets are used.

Count exact shift triples in Q(t), encoded by degree-two coefficients with denominator 4 and relation t³=1/2. A rational two-sided root interval checks all nonzero signs, and identically zero remainders are exact. The 144 candidate sums in each model reduce to 85 and 90 after just the final-box test, and to 71 and 72 when both earlier boxes are included. Discarding boundary-only cells cannot lose an interior point of the finite closed-polyhedron partition.

```js

const C=(v=0)=>[4*v,0,0], T=[0,4,0], Q=[0,0,4]; // quadratically encoded, denominator 4
const add=(a,b)=>a.map((x,i)=>x+b[i]), ss=(a,s)=>a.map(x=>x*s), neg=a=>ss(a,-1), sub=(a,b)=>add(a,neg(b));
const timesT=a=>[a[2]/2,a[0],a[1]], timesI=a=>[a[1],a[2],2*a[0]];
const M=10000000000000000n,L=7937005259840997n,U=L+1n;
if(!(2n*L**3n<M**3n&&2n*U**3n>M**3n))throw Error("cube interval");
function sgn(a){if(a.every(x=>x===0))return 0;const [p,q,r]=a.map(x=>BigInt(x));const lo=p*M*M+q*M*(q<0n?U:L)+r*(r<0n?U*U:L*L),hi=p*M*M+q*M*(q<0n?L:U)+r*(r<0n?L*L:U*U);if(lo>0n)return 1;if(hi<0n)return -1;throw Error("ambiguous "+a);}
const max=(a,b)=>sgn(sub(a,b))>=0?a:b,min=(a,b)=>sgn(sub(a,b))<=0?a:b;
const S=[[C(),C()],[sub(T,C(1)),C(1)],[sub(T,C(1)),sub(C(1),ss(Q,2))],[sub(ss(T,2),C(1)),sub(C(2),ss(Q,2))]];

function mk(which){
 const z=[C(),C(),C()], initial=[z];
 let lo, side, w0, w1;
 if(!which){
  lo=[C(-1),C(-.5),C(-.5)];side=ss(Q,2);w0=[C(2),C(1),C(1)];w1=[ss(T,2),ss(Q,2),C(1)];
  for(let j=1;j<3;j++)for(let a of [-1,1])for(let b of [-1,1]){const v=z.slice();v[0]=C(a);v[j]=C(b);initial.push(v);}
 }else{
  lo=[C(-.5),C(-.5),C(-.25)];side=T;w0=[C(1),C(1),C(.5)];w1=[T,C(1),Q];
  for(let a of [-.5,.5])for(let b of [-.5,.5])for(let c of [-.5,.5])initial.push([C(a),C(b),C(c)]);
 }
 const m=new Map, possible=new Map, hullOnly=new Map;
 const f=(width,v)=>lo.map((x,i)=>[sub(x,v[i]),sub(add(x,width[i]),v[i])]);
 function good(rectos){
  const norm=Array.from({length:3},(_,i)=>[rectos.map(r=>r[i][0]).reduce(max),rectos.map(r=>r[i][1]).reduce(min)]);
  if(which)for(const v of norm){v[0]=max(v[0],C(-.5));v[1]=min(v[1],C(.5));}
  if(norm.some(([x,y])=>sgn(sub(y,x))<=0))return false;
  const d=norm.map(([x,y])=>max(C(),max(x,neg(y))));
  return which?sgn(sub(d.reduce(add,C()),C(.75)))<0:!([add(d[0],d[1]),add(d[0],d[2]),add(d[1],d[2])].some(x=>sgn(sub(x,C(1)))>=0));
 }
 for(const g of initial)for(const [a,b] of S)for(const [c,d] of S){
  const u=which?[a,C(),ss(b,.5)]:[ss(a,2),b,C()];
  const w=which?[C(),c,ss(timesI(d),.5)]:[ss(timesT(c),2),C(),d];
  const gu=g.map((v,i)=>add(v,u[i])), v=gu.map((e,j)=>add(e,w[j]));
  if(v.flat().some(x=>!Number.isInteger(x)))throw Error("encoding");
  const key=JSON.stringify(v), R=[f(w0,g),f(w1,gu),f([side,side,side],v)];
  m.set(key,v);
  if(good(R.slice(2)))hullOnly.set(key,v);
  if(good(R))possible.set(key,v);
 }
 return {distinct:m.size,hullOnly:hullOnly.size,possible:possible.size,offsets:[...possible.values()]};
}
const F=mk(0),B=mk(1);if([F.distinct,F.hullOnly,F.possible,B.distinct,B.hullOnly,B.possible].join()!=="144,85,71,144,90,72")throw Error("counts");
console.log([F.possible,B.possible]);

```

The [affine-aligned FCC/BCC six-move comparison](https://github.com/eliottcassidy2000/math/blob/5849343273ad070ca3f2cd032cf4fd6dff1a1554/research/cauchy-mondrian-fcc-bcc-optimal-affine-six-translations.md) is a different question: it affinely aligns period lattices first. None of these constructions changes angular defects by a rigid translation or treats the Petersen quotient as a dissection.
