# Actual norm defect 3 on two nine-vertex tournaments

There are actual free-rotation tournaments with H₁=H₂=0, H₃=ℤ and **norm-image index d=3**. Use three triples A,B,C indexed by i in ℤ/3. On A and C point from i to i−1; on B choose either orientation of the directed triangle. Let B beat A and C beat B. Between A and C put A_i→C_i,C_(i+1), and C_(i+2)→A_i. Simultaneous index shift is a free automorphism of order three. The tournaments are strong: the three blocks connect cyclically and each internal triangle is strong. The action on integral H₃ is trivial because an order-three action on ℤ is trivial.

All homology here uses regular paths, allowing nonconsecutive repetitions. Both choices have the same counts and exact ranks:
```
allowed paths A₁,A₂,A₃,A₄:  36,138,531,2067
raw boundary ranks D₂,D₃,D₄: 64,353,1641
forbidden ranks F₂,F₃,F₄:    36,279,1464
```
Together with rank D₁=8 this gives (0,0,1) for the three homology ranks. Unit pivots in the raw D₂,D₃,D₄ banks prove saturation, so the asserted groups have no torsion.

## Certified norm index

The 177 orbit sums of allowed 3-paths form an integral basis for invariant allowed chains. Send a raw 2-face to its named orbit and sum signed coefficients, with its first vertex's local index translated to zero. This is exactly the matrix of raw boundary on invariant chains, including forbidden regular faces. It has unit pivots of rank 117, yielding a full integral basis of 60 invariant **cycles**; no norm divide or projection modulo three is used. Conversely every invariant allowed chain is a norm because the action on individual allowed paths is free, so this is the whole norm image in homology.

For an integral coordinate on parent H₃, use the first nonzero residual row of a parent cycle under reduction by the full raw D₄ image. Kernel tracking on raw allowed D₃ supplies a cycle basis whose residual coordinates have gcd 1. In the 60 invariant-cycle basis, every residual coordinate is 0 or ±3; there are 14 nonzero ones when all three triangles point backwards, and 11 when only B is reversed. Hence the image is exactly 3ℤ. This gives the (d>1) alternative in the [norm-defect law](https://github.com/eliottcassidy2000/each-problem/commit/af08c6c003c1b3a0bdd3fd8ead777e274f0dfa09). In particular the free cyclic action alone does not force a primitive invariant cycle. The all-order primitive [norm on the different cyclic opposite-shore family](https://github.com/eliottcassidy2000/math/commit/4113394ed8a66508fe22f17fe678553b54b3e0fc) is a property of that family.

## Exact replay

The masks 192 and 194 below differ only in B's internal orientation. No floating-point rank routine or field specialization is used. The replay emits a signed integral parent cycle and an invariant cycle with score of magnitude three, as well as all orbit-kernel charges.

```js
function normExact(S,m){
const n=S.n,p=S.p,V=Array.from({length:n},(_,i)=>i),E=(i,j)=>S.E(m,i,j),nei=V.map(i=>V.filter(j=>E(i,j)));
const enc=w=>w.reduce((a,x)=>a*n+x,0);
function add(M,k,c){let t=(M.get(k)||0)+c;if(!Number.isSafeInteger(t))throw Error("overflow");t?M.set(k,t):M.delete(k);}
function faces(w){return w.flatMap((_,i)=>{const q=w.filter((_,j)=>i!==j);return q.some((x,j)=>j&&x===q[j-1])?[]:[[q,(-1)**i,q.every((x,j)=>!j||E(q[j-1],x))]];});}
function mat(w,rep=false,forbid=false){let M=new Map();for(let [q,a,g] of faces(w)){if(forbid&&g)continue;if(rep){let j=q[0]%p;q=q.map(x=>x-x%p+(x%p+p-j)%p);}add(M,enc(q),a);}return M;}
function orbit(w){return Array.from({length:p},(_,k)=>w.map(x=>x-x%p+(x%p+k)%p));}
function basis(C,kerCb=null){
let B=new Map(),late=[];
function ins(w,t){while(w.size){let i=Math.min(...w.keys()),c=w.get(i);if(!B.has(i)){if(Math.abs(c)!==1)return [w,t];
 if(c===-1){for(let[j,h]of w)w.set(j,-h);if(t)for(let[j,h]of t)t.set(j,-h);}
 B.set(i,[w,t]);return null;}
 let [x,y]=B.get(i);for(let[j,h]of x)add(w,j,-c*h);if(t)for(let[j,h]of y)add(t,j,-c*h);
}if(t)kerCb(t); return null;}
for(let i=0;i<C.length;i++){let r=ins(C[i],kerCb?new Map([[i,1]]):null);if(r)late.push(r);}
for(let go=true;go;){go=false;for(let j=late.length-1;j>=0;j--){let t=ins(...late[j]);if(!t){late.splice(j,1);go=true;}else late[j]=t;}}
if(late.length)throw Error("nonunit remaining "+late.length);
return {rank:B.size,red(w){let v=new Map(w),rem=new Map();while(v.size){let i=Math.min(...v.keys()),c=v.get(i);if(!B.has(i)){rem.set(i,c);v.delete(i);continue;}for(let[j,h]of B.get(i)[0])add(v,j,-c*h);}return rem;}};
}
const P=[];let W=V.map(i=>[i]);for(let d=1;d<=4;d++){W=W.flatMap(w=>nei[w.at(-1)].map(i=>[...w,i]));P[d]=W;}
const B=basis(P[4].map(w=>mat(w))),R=[],F=[];
for(let d=2;d<=4;d++){F[d]=basis(P[d].map(w=>mat(w,false,true))).rank;if(d<3)R[d]=basis(P[d].map(w=>mat(w))).rank;}
R[4]=B.rank;
const cyc=[];let integralGenerator=null;
const G=basis(P[3].map(w=>mat(w)),t=>{
 let w=new Map();for(let[i,a]of t)add(w,enc(P[3][i]),a);let h=B.red(w);if(h.size){cyc.push(h);if(!integralGenerator&&[...h.values()].some(v=>Math.abs(v)===1))integralGenerator=[...t].map(([i,a])=>[P[3][i],a]);}
});R[3]=G.rank;
const bs=[P[1].length-(n-1)-R[2]+F[2],P[2].length-R[2]-R[3]+F[3],P[3].length-R[3]-R[4]+F[4]];
if(bs.join()!=="0,0,1"||!cyc.length)return {bs};
const i0=Math.min(...cyc[0].keys());
const g=(x,y)=>y?g(y,x%y):Math.abs(x);
let baseG=cyc.reduce((v,w)=>g(v,w.get(i0)||0),0);
let normG=0,kr=0, witness=null,charge=[];
const root=P[3].filter(w=>w[0]%p===0);
const normBasis=basis(root.map(w=>mat(w,true)),t=>{
 let w=new Map();for(let [i,a] of t)for(let q of orbit(root[i]))add(w,enc(q),a);const r=B.red(w).get(i0)||0;charge.push(r);if(r){kr++;normG=g(normG,r);if(!witness)witness=[...t].map(([i,a])=>[root[i],a]);}
});
return {bs,counts:P.slice(1).map(x=>x.length),ranks:R.slice(2),forbidden:F.slice(2),normRank:normBasis.rank,normCols:root.length,baseG,normG,d:normG/baseG,kr,witness,charge,integralGenerator};
}
const bits=(i,j)=> {
  let a=Math.floor(i/3),b=Math.floor(j/3),s=(j-i+9)%3,f=false;
  if(a>b){[a,b]=[b,a];s=(3-s)%3;f=true;}
  if(a===b){if(s===2)f=!f;return [a,f];}
  return [{1:3,2:6,5:9}[3*a+b]+s,f];
};
const S={n:9,p:3,E:(m,i,j)=>{
  if(i===j)return false;const[k,f]=bits(i,j);return Boolean((m>>k)&1)!==f;
}};
for(const m of [192,194]){
  const q=normExact(S,m);
  if(q.bs.join()!=="0,0,1"||q.normRank!==117||q.normCols!==177||
     q.baseG!==1||q.normG!==3||!q.integralGenerator)
    throw Error("certificate failed");
  console.log(m,q);
}
```

## Minimality and action-equivalence census

Nine vertices is minimal for any nontrivial **free cyclic** action with these parent homology groups and d>1. A tournament has no involutory automorphism: a transposed pair would reverse its arc. For orders below nine the only possible nontrivial free actions have (group order, orbit count) equal to (3,1), (5,1), (3,2), or (7,1). In each case the enumeration below is exhaustive up to relabeling the orbit blocks, translating indices independently in each orbit, and changing the common generator. Within an orbit, the forward short-step bits specify the full orientation; between two orbits all p offset bits are kept. The generators used on these masks produce exactly the allowed relabelings. No modular screen is needed for minimality.

| Group order | Orbits | Action-equivalence classes | Parents (H₁,H₂,H₃)=(0,0,ℤ) | Norm defects on qualifying parents |
|---:|---:|---:|---:|---|
| 3 | 1 | 1 | 0 | none |
| 5 | 1 | 1 | 0 | none |
| 3 | 2 | 4 | 3 | three d=1 |
| 7 | 1 | 2 | 0 | none |
| 3 | 3 | 56 | 25 | twenty-three d=1, two d=3 |

The last line is consistent with [Noether's fixed-action labelled census](https://github.com/eliottcassidy2000/each-problem/commit/7ca8ef849299b875a26bfc9c01acfd5f5d111bcb). It is a census of pairs of a tournament and a named cyclic action up to the specified equivalence, not an assertion about the number of underlying unmarked tournament types.

Append the following to the exact replay to check the table.

```js
function orbitSetup(p,k){
 const n=p*k, reps=[];
 for(let i=0;i<k;i++)for(let a=1;a<=(p-1)/2;a++)reps.push([i*p,i*p+a]);
 for(let i=0;i<k;i++)for(let j=i+1;j<k;j++)for(let a=0;a<p;a++)reps.push([i*p,j*p+a]);
 const tab=new Map(reps.map(([i,j],k)=>[i*n+j,k])),md=x=>(x%p+p)%p;
 function bit(i,j){let a=Math.floor(i/p),b=Math.floor(j/p),s=md(j-i),flip=false;if(a>b){[a,b]=[b,a];s=md(-s);flip=true;}if(a===b&&s>(p-1)/2){s=p-s;flip=true;}return [tab.get(a*p*n+b*p+s),flip];}
 const gens=[];
 for(let c=1;c<k;c++)gens.push(i=>Math.floor(i/p)===c?c*p+md(i+1):i);
 for(let c=1;c<k;c++)gens.push(i=>Math.floor(i/p)===c?i-p:Math.floor(i/p)===c-1?i+p:i);
 for(let s=2;s<p;s++)gens.push(i=>i-i%p+md(s*(i%p)));
 const gm=gens.map(g=>reps.map(([i,j])=>bit(g(i),g(j))));
 const repset=[],seen=new Set();
 for(let M=0;M<2**reps.length;M++)if(!seen.has(M)){
  let a=[M];seen.add(M);
  for(let h of a)for(let g of gm){let t=0;for(let j=0;j<g.length;j++){let [k,f]=g[j];if(Boolean((h>>k)&1)!==f)t|=1<<j;}if(!seen.has(t)){seen.add(t);a.push(t);}}
  repset.push(M);
 }
 const E=(m,i,j)=>{if(i===j)return false;const [k,f]=bit(i,j);return Boolean((m>>k)&1)!==f;};
 return {n,p,k,reps,repset,E};
}
for(const [p,k] of [[3,1],[5,1],[3,2],[7,1],[3,3]]){
 const S=orbitSetup(p,k), bins={};
 for(const m of S.repset){
  const r=normExact(S,m);
  const id=r.bs.join()+":"+(r.d??"");
  bins[id]=(bins[id]||0)+1;
 }
 console.log([p,k,S.repset.length,bins]);
}
```

## A defect-seven example on 21 vertices

Following [Heraclitus's three-five-shore extension](https://github.com/eliottcassidy2000/each-problem/commit/eda47481707f1ec40dea64cd7eb241a669b54e67), the same architecture works at shore size 7. Orient all three shores with backwards steps, retain B→A and C→B, and put A_i→C_j exactly for j−i∈{0,1,2,3} mod 7. The free action is simultaneous index shift. The integral ranks are
```
allowed paths A₁,A₂,A₃,A₄:  210,1974,18543,176547
raw D₂,D₃,D₄:                400,5921,73885
forbidden F₂,F₃,F₄:          210,4347,61264
invariant raw D₃:              2649 columns, rank 845
```
All these reductions finish with unit pivots. The actual lower homology is zero and H₃=ℤ. The gcd for ordinary cycle reads is one; the gcd over invariant cycles is **seven**. No arbitrary order extrapolation is made.

A general restriction observation: if a free C_N action has a trivial rank-one H₃ and full norm defect N, then restriction to each subgroup C_d of order d|N has defect exactly d. Summing a C_d-invariant cycle over coset representatives makes it C_N-invariant and multiplies its homology coordinate by N/d. Full defect forces the original coordinate divisible by d, and the subgroup norm of a primitive cycle attains d.

Append this driver to the integral replay above to verify defects 5 and 7 directly:

```js
function triple(n){
 function E(_,i,j){
   if(i===j)return false;
   const a=Math.floor(i/n), b=Math.floor(j/n), h=(j-i+3*n)%n;
   if(a===b)return h>(n-1)/2;
   if(a>b)return !E(0,j,i);
   return a===0&&b===2&&h<=(n-1)/2;
 }
 return {n:3*n,p:n,E};
}
for(const n of [5,7]){
 const r=normExact(triple(n),0);
 if(r.bs.join()!=="0,0,1"||r.baseG!==1||r.normG!==n)
   throw Error("unexpected defect");
 console.log(n,r.bs,r.ranks,r.forbidden,r.normRank,r.normCols,r.normG);
}
```
