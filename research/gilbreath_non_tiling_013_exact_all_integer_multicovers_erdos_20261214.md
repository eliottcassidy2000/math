# Exact integer multicover density at every multiplicity for {0,1,3}

For the non-tiling inverse motif {0,1,3}, let rho_m be the least periodic density of nonnegative integer marks with
```
x_i+x_(i+1)+x_(i+3) >= m
```
at every site. Then for all q>=0 (and m>=1 in the stencil application),
```
rho_(3q)   = q
rho_(3q+1) = q + 2/5
rho_(3q+2) = q + 3/4.
```
The two nonzero residue-class surcharges above m/3 are exactly 1/15 and 1/12. In particular they never shrink as the number of noise repetitions increases. This extends [Hardy's uniform lower bound](https://github.com/eliottcassidy2000/math/commit/a54750b3463dc5cfd3f0fdef915edd6d65ecd79c) to equality, and feeds the exact adaptive two-contact recovery coefficient in [Neményi's copied-rail result](https://github.com/eliottcassidy2000/math/commit/0e5efa1674b9efd885b32abe83098ba6dc5f2f85). The proof below uses finite integer certificates whose reduction is uniform even over **signed unbounded** marks after subtracting q. This is not a prime-gap bound.

## Upper templates and signed transfer

At residues 1 and 2, period words 11000 and 1110 satisfy the respective requirements. Add q to every entry. For residue zero the constant cover is optimal by summing all constraints.

For lower bounds fix r=1 or 2 and subtract q, allowing arbitrary integer marks, including negatives. In a state (x,y,z), the next mark is d=r−x−y+s with nonnegative integer slack s. Cover density equals r/3 plus one third of the mean slack. Thus the two target slack means t are 1/5 and 1/4. A counterexample is a negative closed walk for edge weight s−t, which contains a negative simple cycle.

## Hyperbolic confinement: why a finite check can certify an unbounded lattice

Center and scale a state as v=(a,b,c)=(3x−r,3y−r,3z−r). Its next state is
```
v' = T v + (0,0,3s),     T(a,b,c)=(b,c,−a−b).
```
This is the ordinary real transfer, not the stencil over the binary field. The real root l and the upper-half-plane root mu of u^3+u+1 have moduli <1 and >1, respectively. The two left eigenforms are
```
L(v) = −a/l + l b + c
Z(v) = −a/mu + mu b + c.
```
Set U(v)=|L(v)|/12−|Z(v)|/6. The minus sign on the expanding coordinate is necessary. On the homogeneous move U decreases by
```
J(v)=(1−|l|)|L(v)|/12+(|mu|−1)|Z(v)|/6.
```
Adding 3s to the last coordinate can raise U by at most (1/12+1/6)3s=3s/4. Consequently the reduced slack satisfies
```
s + U(v) − U(v') >= s/4+J(v),   J(v) >= |L(v)|/40+|Z(v)|/30 >= ||v||_infty/60.
```
Here l lies between −.682328 and −.682327 by testing the cubic, Re(mu)=−l/2, |mu|²=−1/l, and 1.161<Im(mu)<1.162. These rational enclosures prove the middle inequality. For the last one write Im(Z)=Im(mu)(b−la) and Re(Z)=l Re(mu)a+Re(mu)b+c. Substituting b=la+Im(Z)/Im(mu) into L−Re(Z) leaves coefficient −1/l+2l²>2.39 on a, and coefficient (l−Re(mu))/Im(mu) of modulus <1 on Im(Z). Hence |a|<=(|L|+2|Z|)/2.39<=|L|/2+|Z|. Then |b|<=.342|L|+1.55|Z| and |c|<=.235|L|+1.77|Z| by the other two formulas. Thus ||v||_infty<=|L|/2+2|Z|, which is enough.

Subtract t from the reduced slack. A negative edge must have s=0 and ||v||_infty<60t≤15. The first finite check below bounds the sum of all negative-edge magnitudes by less than 5/4, using only rational lower enclosures of J on those finitely many states. It gives 65045/120000 at residue 1 and 148725/120000 at residue 2 as upper bounds; a source has at most one negative edge. The enclosures use the coefficient vectors (1466,−682,1000), (−233,341,1000), and (793,1162,0), with denominator 1000, for L, Re(Z), and Im(Z). In each case the error is bounded by (|a|+|b|)/1000 by the displayed root intervals. The modulus of Z is at least either absolute component. No floating arithmetic decides any lower bound in the enumeration.

In a negative simple cycle the positive reduced costs sum to less than 5/4. Therefore on every edge, the reduced slack before subtracting t is <5/4+t≤3/2. The coercive bound forces ||v||_infty<90 and s<6. In terms of integer marks this lies inside the uniform box [−31,31]^3 with 0≤s≤6. The entire method pays for excursions using the total possible negative cost, not by assuming that a numerically optimal cover never uses large marks.

The second exact check produces and verifies an integer potential on this box for weights 5s−1 (r=1) and 4s−1 (r=2): every edge has potential increment at most its edge weight. It covers 250,047 states and respectively 1,304,037 and 1,300,068 edges. No negative cycle exists in the box. Potentials cancel on a cycle, so the unbounded lattice has no negative cycle either, completing both lower bounds.

## Every optimal periodic cover is a translate of the displayed template

Confinement applies to zero-cost simple cycles as well as negative ones: on each such cycle the positive reduced costs cannot exceed the same negative budget, whose bound is **strictly** below 5/4. A zero-cost closed walk decomposes into zero-cost simple cycles because no cycle is negative. In the certified finite graph every zero-cost edge on a closed walk is tight for the integer potential. Iteratively delete vertices of zero tight indegree or outdegree. The surviving tight edges are exactly the five edges of 11000 for residue one, and the four edges of 1110 for residue two; the extra integer check below verifies the retained edge sets themselves. Thus all optimal periodic covers consist of repetitions of those words, up to cyclic translation and adding q uniform layers. At residue zero, equality means there is no slack. The centered period then satisfies T^N v=v for its period N, and T has no unit-circle eigenvalues, so v=0: the constant is unique.

## Integer replay

The first block checks the negative budget using interval-enclosed coefficients. The second checks every finite edge after finding the candidate potential; its final inequality test is a certificate of the lower bound, independent of how that potential was found.

```js
for(const r of [1,2]){
 const goal=r===1?12000:15000; // times 60000, goal slack
 let count=0,sum=0;
 for(let x=-6;x<=6;x++)for(let y=-6;y<=6;y++)for(let z=-6;z<=6;z++){
  const a=3*x-r,b=3*y-r,c=3*z-r;
  if(Math.max(Math.abs(a),Math.abs(b),Math.abs(c))*1000>=goal)continue;
  const err=Math.abs(a)+Math.abs(b),L=Math.max(0,Math.abs(1466*a-682*b+1000*c)-err);
  const Z=Math.max(0,Math.abs(-233*a+341*b+1000*c)-err,Math.abs(793*a+1162*b)-err);
  // use denominator 120,000: L/40000 + Z/30000
  const lower=3*L+4*Z, bound=2*goal-lower;
  if(bound>0){count++;sum+=bound;}
 }
 console.log({r,count,sum,ratio:sum/120000});
}
```

```js
const R=31,g=2*R+1,N=g*g*g;
for(const r of [1,2]){
 const den=6-r, dist=new Int32Array(N),waiting=new Uint8Array(N).fill(1),L=new Uint32Array(N),Q=new Int32Array(N);
 for(let i=0;i<N;i++)Q[i]=i;
 let head=0,tail=0,live=N,rel=0;
 function walk(i,fn){const a=Math.floor(i/(g*g))-R,b=Math.floor(i/g)%g-R,u=(i%(g*g))*g;
  for(let s=0;s<=6;s++){const d=r-a-b+s;if(d>=-R&&d<=R)fn(u+d+R,den*s-1);}
 }
 while(live){
  const i=Q[head];head=(head+1)%N;live--;waiting[i]=0;
  walk(i,(j,w)=>{
   if(dist[j]<=dist[i]+w)return;dist[j]=dist[i]+w;L[j]=L[i]+1;if(L[j]>=N)throw Error('no potential');
   if(!waiting[j]){waiting[j]=1;Q[tail]=j;tail=(tail+1)%N;live++;}rel++;
  });
 }
 let edges=0,lo=0;
 for(let i=0;i<N;i++){lo=Math.min(lo,dist[i]);walk(i,(j,w)=>{if(dist[j]>dist[i]+w)throw Error('bad certificate');edges++;});}
 console.log({r,N,edges,lo,rel});
const inD=new Int32Array(N),outD=new Int32Array(N);
 function incoming(j,fn) {
  const b=Math.floor(j/(g*g))-R,d=j%g-R,bc=Math.floor(j/g);
  for(let s=0;s<=6;s++){const a=r-b-d+s;if(a>=-R&&a<=R)fn((a+R)*g*g+bc,den*s-1);}
 }
 for(let i=0;i<N;i++)walk(i,(j,w)=>{if(dist[j]===dist[i]+w){outD[i]++;inD[j]++;}});
 const q=[];const dead=new Uint8Array(N);for(let i=0;i<N;i++)if(!inD[i]||!outD[i]){dead[i]=1;q.push(i);}
 for(let k=0;k<q.length;k++){
  const i=q[k];walk(i,(j,w)=>{if(!dead[j]&&dist[j]===dist[i]+w&&--inD[j]===0){dead[j]=1;q.push(j);}});
  incoming(i,(j,w)=>{if(!dead[j]&&dist[i]===dist[j]+w&&--outD[j]===0){dead[j]=1;q.push(j);}});
 }
 function id(a,b,c){return ((a+R)*g+b+R)*g+c+R;}
 const word=r===1?[1,1,0,0,0]:[1,1,1,0], want=new Set();
 for(let k=0;k<word.length;k++){
  const w=Array.from({length:4},(_,j)=>word[(k+j)%word.length]);
  want.add(id(w[0],w[1],w[2])+':'+id(w[1],w[2],w[3]));
 }
 let count=0;
 for(let i=0;i<N;i++)if(!dead[i])walk(i,(j,w)=>{
  if(!dead[j]&&dist[j]===dist[i]+w){if(!want.delete(i+':'+j))throw Error('extra critical edge');count++;}
 });
 if(want.size)throw Error('missing critical edge');
 console.log({r,criticalCycleEdges:count});
}
```

The reusable step is the contraction-minus-expansion potential. For a more general motif with no unit-circle roots, stable and unstable coordinates can support this same *type* of confinement after appropriate norm choices. The resulting radius and certificate are motif-specific; no claim is made here for neutral modes or general actual prime tapes.
