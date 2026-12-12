# Five panel coordinates need only 840 grid points, and one prime is enough in any dimension

2026-12-12. [Hardy’s Fermat-prime construction](https://github.com/eliottcassidy2000/math/commit/c5455700808c62542705060917b13d2aadb3157a) reconstructs a labelled downward-closed panel complex from the gluing group’s order. Pairwise coprimality is useful but not necessary. Among rectangular boards reconstructing **every** labelled complex with the singleton panels, the least board sizes in dimensions 3,4,5 are respectively **24, 120, 840**, attained by alphabets (2,3,4), (2,3,4,5), (2,3,4,5,7). Further, there is a one-prime construction in every dimension: the order is then a pure p-power and its one exponent already reconstructs every face.

## The order formula for arbitrary alphabets

Write Δ for the downward-closed panel family, w_J=∏_(j∈J)(q_j−1), and define Hardy’s boundary reads
```
m_i = Σ_(J≠∅, J∈Δ, i∉J, J+i∉Δ) w_J.
```
For arbitrary integer alphabet sizes q_i≥2,
```
|gluing group| = (∏_i q_i^(m_i)) / g,
g = gcd_(F∈Δ) ∏_(i∉F) q_i .
```
To prove this, start with the saturated integral lattice S of the full rational panel space, retaining the constants. Its basis is the tensor of constants and nonzero-label indicators with supports in Δ; it is a subset of the corresponding entire integral tensor basis. Orthogonalize indicators on each coordinate by subtracting their constant part. This is a triangular rational change with determinant one because Δ contains the lower faces. At active coordinate i the centered coordinate Gram matrix has determinant 1/q_i (it is I−J/q_i on q_i−1 vectors). At each inactive coordinate the constant has squared norm q_i. Thus the Gram determinant contributes to the exponent of q_i by +w_F for every F not containing i and −w_(F−i) for every F containing i. Terms cancel in pairs across adjacent faces, leaving m_i. The empty face cancels since each singleton is present.

For augmentation, identify S* with homomorphisms S→Z. The integral board pairs onto S* because S is primitive. The image of the board zero-sum lattice is exactly the hyperplane of functionals vanishing on the all-one vector, and the projection gluing group is its image in S*/S (identify S with the integral inner-product image). The quotient by that image is detected by evaluation on the all-one vector, modulo the gcd g of such evaluations on S. A basis tensor of support F has total sum ∏_(i∉F)q_i. Hence divide the Gram determinant by g, not by g². This is the index analogue of [Ramanujan’s augmentation correction](https://github.com/eliottcassidy2000/math/commit/5242998f09b40789dd0d88b641130055dd107bd1).

## Sharp tiny grids

Repeated alphabet sizes cannot distinguish all labelled complexes for d≥3: swap equal-size coordinates and choose a pair panel involving exactly one of them and a third coordinate. So one need only test sorted distinct sizes. The least distinct triples and quadruples already succeed. Through product 840 there are exactly two distinct quintuples, the displayed winner and (2,3,4,5,6). The latter identifies the complexes with maximal panels {234,15} and {23,145}, both with order 2^138·3^69·5^11. The replay enumerates all 9, 114, and 6,894 singleton-containing complexes in these dimensions. For the five-coordinate winner all 6,894 prime-exponent signatures are distinct. It also independently compares the mixed formula to exact Gram determinants on 18 small boards. The 840 construction need not encode each boundary separately; it reconstructs from their joint weighted signature.

## One prime, arbitrarily many coordinates

Fix p prime, d≥2, B=4d, and take q_i=p^(a_i) with a_i=B·2^i for i=0,…,d−1. Let A=Σ a_i. In the binary subset order J↦Σ_(i∈J)2^i, consecutive weights w_J grow by ratio at least p^B(1−p^−B)^d≥2^(4d−1)>2A+1. Indeed w_J is p^(B·binary(J)) times a product of at most d factors each at least 1−p^−B. Thus for each nonempty J, A(1+Σ_(K<J)w_K)<w_J.

The single recovered exponent is e=Σ_i a_i m_i−v_p(g). The coefficient on w_J in the first term is
```
Σ_(i∉J) a_i [1_(J∈Δ) − 1_(J+i∈Δ)]
```
and lies between 0 and A. Given distinct proper complexes, let J be the greatest face where they differ. All strict supersets agree, so the coefficient difference at J has magnitude Σ_(i∉J)a_i≥1. Every higher coefficient agrees, while the lower coefficients and the gcd correction can change e by at most A(Σ_(K<J)w_K+1), too small to cancel. The full complex has e=0. Every proper singleton-containing complex has a nonempty maximal face with positive coefficient, and e>0 by the same domination of the possible gcd correction. This proves injectivity using only a single prime, with no reliance on existence of further Fermat primes. Reconstruction can be done by enumerating candidates or by descending the superincreasing face weights. This is about marked coordinate complexes, not arbitrary isomorphism classes or a construction of absolute shtuka.

## Exact replay
```js

function comp(d){
 const start=1+Array.from({length:d},(_,i)=>2**(1<<i)).reduce((x,y)=>x+y,0);
 const out=[];
 function walk(j,m){ if(j===1<<d){out.push(m>>>0);return;}
  if((j&(j-1))===0){walk(j+1,m);return;}
  walk(j+1,m);
  for(let b=j;b;b&=b-1){const k=j^(b&-b);if(!(m>>>k&1))return;}
  walk(j+1,m|1<<j);
 }
 walk(1,start);return out;
}
function scan(q,A){
 const d=q.length,n=1<<d, W=Array.from({length:n},(_,i)=>q.reduce((w,x,j)=>w*(i>>j&1?x-1:1),1));
 const sig=new Map();let max=0, dup=0,ex=null;
 for(const m of A){
  const z=Array(d).fill(0);
  for(let j=1;j<n;j++)if(m>>>j&1)for(let h=0;h<d;h++)if(!(j>>h&1)&&!(m>>>(j|1<<h)&1))z[h]+=W[j];
  const key=z.join();
  if(sig.has(key)){dup++;ex??=[sig.get(key),m,z];}else sig.set(key,m);
  max=Math.max(max,...z);
 }
 return [A.length,dup,max,ex];
}

function scanMixed(q,A){
 const d=q.length,n=1<<d, W=Array.from({length:n},(_,i)=>q.reduce((w,x,j)=>w*(i>>j&1?x-1:1),1));
 const P=[],tmp=q.map(n=>{const f={};for(let i=2;i<=n;i++)if(n%i===0){if(!P.includes(i))P.push(i);while(n%i===0){n/=i;f[i]=(f[i]??0)+1;}}return f;});
 const exp=P.map(p=>tmp.map(o=>o[p]??0));
 const losses=exp.map(v=>Array.from({length:n},(_,i)=>v.reduce((s,x,h)=>s+(i>>h&1?0:x),0)));
 const seen=new Map();
 for(const m of A){
  const z=Array(d).fill(0),g=Array(P.length).fill(100);
  for(let j=0;j<n;j++)if(m>>>j&1){
   for(let i=0;i<P.length;i++)g[i]=Math.min(g[i],losses[i][j]);
   if(j)for(let h=0;h<d;h++)if(!(j>>h&1)&&!(m>>>(j|1<<h)&1))z[h]+=W[j];
  }
  const key=exp.map((a,i)=>a.reduce((x,y,j)=>x+y*z[j],-g[i])).join(",");
  if(seen.has(key))return [seen.get(key),m,key];
  seen.set(key,m);
 }
 return null;
}
function tuples(d,B){
 const A=[];
 function gen(i,m,p,r){if(!r){A.push([p,m]);return;}
  for(let j=i;p*j*(j+1)**(r-1)<=B;j++)gen(j+1,m.concat(j),p*j,r-1);
 }
 gen(2,[],1,d);return A.sort((a,b)=>a[0]-b[0]);
}

const G=(a,b)=>b?G(b,a%b):a;
function gramCheck(q,m){
 const F=Array.from({length:1<<q.length},(_,i)=>i).filter(j=>m>>>j&1);
 const n=q.reduce((x,y)=>x*y,1),basis=[];
 for(let j=0;j<n;j++){
  let z=j;const v=q.map(a=>{const x=z%a;z=Math.floor(z/a);return x;});
  const J=v.reduce((s,x,i)=>s+(x?1<<i:0),0);
  if(F.includes(J))basis.push(v);
 }
 const M=basis.map(a=>basis.map(b=>BigInt(q.reduce((z,x,i)=>z*(a[i]&&b[i]?+(a[i]===b[i]):a[i]||b[i]?1:x),1))));
 let p=1n;
 for(let k=0;k<M.length-1;k++){
  const a=M[k][k];if(a<=0n)throw Error("Gram pivot");
  for(let i=k+1;i<M.length;i++)for(let j=k+1;j<M.length;j++)M[i][j]=(a*M[i][j]-M[i][k]*M[k][j])/p;
  p=a;
 }
 const D=M.at(-1).at(-1);
 let det=1n,g=0;
 const W=j=>BigInt(q.reduce((z,x,i)=>z*(j>>i&1?x-1:1),1));
 for(const j of F)g=G(g,q.reduce((z,x,i)=>z*(j>>i&1?1:x),1));
 for(let i=0;i<q.length;i++){
  let mi=0n;
  for(const j of F)if(j&&!(j>>i&1)&&!(m>>>(j|1<<i)&1))mi+=W(j);
  det*=BigInt(q[i])**mi;
 }
 if(det!==D||D%BigInt(g))throw Error("Gram formula");
}
for(const q of [[2,3,4],[2,4,8]])for(const m of comp(3))gramCheck(q,m);
const A=comp(5), t=tuples(5,840);
const results=t.map(([v,q])=>[v,q,scanMixed(q,A)]);
if(A.length!==6894||JSON.stringify(results)!==
 JSON.stringify([[720,[2,3,4,5,6],[218455,50529111,"138,69,11"]],[840,[2,3,4,5,7],null]]))throw Error("minimum");
if(comp(4).length!==114||scanMixed([2,3,4,5],comp(4))||scanMixed([2,3,4],comp(3)))throw Error("small minima");
const q=Array.from({length:5},(_,i)=>2n**(20n<<BigInt(i)));
const seen=new Set();
for(const m of A){
 let e=0n,g=99999n;
 for(let j=0;j<32;j++)if(m>>>j&1){
  let w=1n,loss=0n;
  for(let h=0;h<5;h++){
   const a=20n<<BigInt(h);
   if(j>>h&1)w*=q[h]-1n;else loss+=a;
  }
  if(loss<g)g=loss;
  if(j)for(let h=0;h<5;h++)if(!(j>>h&1)&&!(m>>>(j|1<<h)&1))e+=w*(20n<<BigInt(h));
 }
 const s=String(e-g);if(seen.has(s))throw Error("single prime");seen.add(s);
}
console.log(results,seen.size);
```
