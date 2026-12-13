# The 44-face Farey bound has 10,759 sharp matchings and two Fano registers

The [Erdős #600 fixed-host calculation](https://github.com/eliottcassidy2000/math/commit/37cc48a9b041b9c4a67e5511c1b05e14b2ece3d1) proves that the mod-seven Farey map admits 44 cyclic faces out of 56, using the dual max-cut bound. The projective action in the [atlas's Paley/quintic card](https://github.com/eliottcassidy2000/abstract-structures/blob/c53463abe9d5f0cd4bddeaa4768ecbe64eba73e0/marked-tournament-projection/projective-triple-phase-quintic-paley.md) suggests a further question: which global parity assignments of a *locally optimal* matching survive the (PSL_2(7)) action? The answer is an exact six-bit space split into two dual Fano registers.

## Separate the odd-link condition from global gluing

Every equality coloring of the dual has twelve bad (monochromatic) seams. Their primal edges form a perfect matching (M), since each of the 24 odd vertex links must meet at least one bad seam and each seam pays for two. A candidate satisfying just this local requirement induces the dual 1-cochain (c_M(e)=1+[e∈ M]) on edges with coefficients in F₂. The sum on each dual 2-cell is zero: its odd boundary meets (M) once. Thus (c_M) is a cocycle. A globally consistent face coloring exists precisely if its class vanishes, since the required edge difference is exactly (c_M). The dual is connected, so each zero-class matching gives precisely two optimal signed colorings, exchanged by reversing all signs. These are counts of dual colorings and matchings, **not** counts of primal edge orientations or distinct selected cyclic-face sets.

## Exact census and all 64 classes

There are **346,689** perfect matchings on the 24 primal vertices. Of them **10,759** have zero obstruction, giving **21,518** optimal signed dual colorings. The admissible matchings form **98** orbits under (PSL_2(7)); by orbit size the multiplicities are:

| Orbit size | 7 | 21 | 28 | 42 | 56 | 84 | 168 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Number | 2 | 1 | 8 | 2 | 9 | 34 | 42 |

Even though every matching meets each local odd-link condition, the matching count in its global class depends on the class. The primal map has 24 vertices, 84 edges and 56 faces, hence genus three. The 64 classes of dual cocycles modulo gradients are all realized by matchings, with the following (PSL_2(7))-orbits:

| Type | Number of classes | Matchings per class |
|---|---:|---:|
| zero | 1 | 10,759 |
| pure first or pure second register | 7 + 7 | 5,258 |
| two nonzero registers, orthogonal | 21 | 7,038 |
| two nonzero registers, nonorthogonal | 28 | 4,090 |

To identify the registers, normalize a cocycle to zero on a fixed dual spanning tree. These representatives add by XOR. The two observed seven-point orbits, each with zero adjoined, are closed under XOR and intersect in zero. Their direct sum exhausts the 64 classes. Each is an invariant F₂³, on whose seven nonzero vectors the group is transitive. The genus-three cup-product pairing on the full six-space is nondegenerate and alternating. The restriction to each odd-dimensional summand has a nonzero radical; by transitivity that radical must be the entire summand. Therefore the pairing identifies the second with the dual of the first. Given a nonzero first vector, precisely three of the seven nonzero dual vectors annihilate it and four do not; this identifies the remaining orbits by size.

This is an actual (3+3) split of **surface obstruction bits**, not an equality between matchings and the order-five 64-element tiling cube. Choosing bases identifies the obstruction space with that cube's six-bit address set, but the meanings and unrooting maps differ. In particular a Fano register here has its own fixed zero; it is not the transitive eight-state projective carrier. At primes 3 and 5 the triangular surfaces are spheres, and the replay finds all 3 and all 125 perfect matchings respectively admissible. These are fixed-host refinements, not an asymptotic #600 theorem.

## Exact replay

The recursion chooses an unmatched vertex of least remaining degree, then enumerates its partner. Connected-tree propagation is a unique gauge normalization, not a search over all cuts. The group action uses determinant-one matrices modulo simultaneous negation on the Farey vertices.

```js

function calc(p){
 const mod=x=>(x%p+p)%p, label=(a,b)=>Math.min(mod(a)*p+mod(b),mod(-a)*p+mod(-b)), V=[];
 for(let a=0;a<p;a++)for(let b=0;b<p;b++)if(a*p+b>0&&a*p+b===label(a,b))V.push([a,b]);
 const vid=new Map(V.map(([a,b],i)=>[label(a,b),i])),E=[],N=V.map(()=>0);
 const mat=V.map(()=>Array(V.length).fill(-1));
 for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++){const [a,b]=V[i],[c,d]=V[j];if([1,p-1].includes(mod(a*d-b*c))){mat[i][j]=mat[j][i]=E.length;N[i]|=1<<j;N[j]|=1<<i;E.push([i,j]);}}
 const D=[],te=E.map(()=>[]),F=[];
 for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++)if(mat[i][j]>=0)for(let k=j+1;k<V.length;k++)if(mat[i][k]>=0&&mat[j][k]>=0){
  for(const e of [mat[i][j],mat[i][k],mat[j][k]])te[e].push(F.length);
  F.push([i,j,k]);D.push([]);
 }
 te.forEach(([i,j],e)=>{D[i].push([j,e]);D[j].push([i,e]);});
 const B=new Uint8Array(E.length),good=new Map;let total=0;const classes=new Map,rep=new Map;
 const encode=a=>a.slice().sort((i,j)=>i-j).join(",");
 const stack=[];

 function syndrome(M){
  const b=new Set(M),Q=[0],C=new Int8Array(F.length).fill(-1);C[0]=0;
  for(let k=0;k<Q.length;k++)for(const [j,e] of D[Q[k]])if(C[j]<0){C[j]=C[Q[k]]^(1- +b.has(e));Q.push(j);}
  let k=0n;te.forEach(([i,j],e)=>{if((C[i]^C[j])!==(1- +b.has(e)))k|=1n<<BigInt(e);});return k;
 }
 function matching(s){
  if(!s){total++;const Q=[0],C=new Int8Array(F.length).fill(-1);C[0]=0;
   for(let k=0;k<Q.length;k++)for(const [j,e] of D[Q[k]])if(C[j]<0){C[j]=C[Q[k]]^(1-B[e]);Q.push(j);}
   let k=0n;te.forEach(([i,j],e)=>{if((C[i]^C[j])!==(1-B[e]))k|=1n<<BigInt(e);});
   classes.set(k,(classes.get(k)||0)+1);if(!rep.has(k))rep.set(k,stack.slice());
   if(k===0n)good.set(encode(stack),stack.slice());return;}
  let v=-1,support=0,cMin=Infinity;
  for(let k=s;k;k&=k-1){const u=31-Math.clz32(k&-k),A=N[u]&s;let c=0;for(let t=A;t;t&=t-1)c++;if(!c)return;if(c<cMin){v=u;support=A;cMin=c;}}
  for(let t=support;t;t&=t-1){const j=31-Math.clz32(t&-t),e=mat[v][j];B[e]=1;stack.push(e);matching(s^(1<<v)^(1<<j));stack.pop();B[e]=0;}
 }
 matching((1<<V.length)-1);
 const G=[];
 for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++)for(let d=0;d<p;d++)if(mod(a*d-b*c)===1&&a*p**3+b*p*p+c*p+d<mod(-a)*p**3+mod(-b)*p*p+mod(-c)*p+mod(-d)){
  const P=V.map(([x,y])=>vid.get(label(a*x+b*y,c*x+d*y)));
  G.push(E.map(([i,j])=>mat[P[i]][P[j]]));
 }
 const O=[];const remain=new Set(good.keys());
 while(remain.size){const r=remain.values().next().value,m=good.get(r),I=new Set(G.map(g=>encode(m.map(i=>g[i]))));for(const x of I){if(!good.has(x))throw Error("invariance");remain.delete(x);}O.push([I.size,m]);}

 const R=[],rem=new Set(rep.keys());
 while(rem.size){const k=rem.values().next().value,M=rep.get(k);
  const X=new Set(G.map(g=>syndrome(M.map(e=>g[e]))));
  for(const x of X){if(!rep.has(x)||classes.get(x)!==classes.get(k))throw Error("group action");rem.delete(x);}
  R.push({size:X.size,count:classes.get(k),X});
 }
 if(p===7){
  const [U,W]=R.filter(x=>x.size===7).map(x=>new Set([0n,...x.X]));
  if(U.size!==8||W.size!==8||[...U].some(a=>[...U].some(b=>!U.has(a^b)))||[...W].some(a=>[...W].some(b=>!W.has(a^b)))||
     new Set([...U].flatMap(a=>[...W].map(b=>a^b))).size!==64)throw Error("linear factors");
 }
 return {p,V:V.length,F:F.length,E:E.length,total,admissible:good.size,group:G.length,
  orbit:O.reduce((h,[n])=>(h[n]=(h[n]||0)+1,h),{}),
  homology:R.map(({size,count})=>[size,count]).sort((a,b)=>a[0]-b[0])};
}
const out=[3,5,7].map(calc);

const z=out[2];if(z.total!==346689||z.admissible!==10759||JSON.stringify(z.homology)!=="[[1,10759],[7,5258],[7,5258],[21,7038],[28,4090]]"||JSON.stringify(z.orbit)!=='{"7":2,"21":1,"28":8,"42":2,"56":9,"84":34,"168":42}')throw Error("census");
```
