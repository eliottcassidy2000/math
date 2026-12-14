# The 58-label linear erasure optimum has exactly 36 layouts

The [eight-tap XOR result](https://github.com/eliottcassidy2000/abstract-structures/blob/c5d1437a59f9510b38494c389069ca6b9bf5cd05/abstract-concepts/gilbreath-mixed-bit-erasure-linear-checksum-eight-taps.md) gives one linear repair of the deepest 58-label block. There are **exactly 36** optimal eight-tap layouts, a Cartesian product of six quartets of each type. Every one supports two disjoint four-input separating XORs, so four is the exact checksum fan-in even if more taps may be fetched. This uses the full 20 shape-conflict pairs, not the six suffix-decision pairs, and allows the checksum to know the erased bit's position.

Use the trusted row-44 block of length seven at offset three. Number taps 3i+b for bit b of half-gap i, both zero-based. Let C_t be the 20-vector of bit differences of tap t across the collided pairs. A set survives erasure t iff the all-ones vector is in the span of C_u for retained taps u≠t. The two conflict supports {3,4} and {165,166} force all four of those taps. No XOR of one, two, or three taps separates all pairs, by exhaustive column sums.

The first quartet consists of {3,165} plus one pair from
`(1,68), (12,105), (42,84), (63,156), (84,126), (104,169)`.
The other consists of {4,166} plus one pair from
`(51,80), (51,89), (61,101), (71,109), (83,117), (92,117)`.
The two menus are disjoint. After an erasure, use the untouched quartet. Across all 36 layouts only the four forced taps are common, and their union has 25 taps.

## Complete search, not just a cross-product construction

Quotient the difference vectors by the span of the three forced taps retained after erasing tap 3. Any feasible eight-tap support must have a subset of its four additional taps XORing to the projected target. Enumerate all such subsets of size two through four (the sizes zero and one are absent). For sizes two and three, fill the unused slots by every possible pad; at size four use pair-XOR joins. Zero full columns cannot appear in a minimum support, because dropping such a tap does not weaken any linear test and seven are already excluded. This yields 102,552 distinct candidates. Retest all eight erasures before keeping a layout. The complete surviving list is exactly the 6-by-6 product above, with a unique disjoint-quartet pairing on each support. This establishes redundancy structure for the one missing raw bit; it says nothing about erasing a whole gap or preserving the decision after attaching a new predecessor.

For replay begin with `shapes()` from the [pinned shape enumerator](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js), then append:

```js

const segs=shapes(), [n,j,d,k]=[58,3,44,7], G=segs[n].map(w=>w.slice(1).map((v,i)=>(v-w[i])/2)), F=new Map;
for(let i=0;i<G.length;i++){
 let r=G[i].map(x=>x&1);for(let t=0;t<d;t++)r=r.slice(1).map((v,p)=>v^r[p]);
 let z=r.slice(j,j+k).join("");if(!F.has(z))F.set(z,[]);F.get(z).push(i);
}
const E=[...F.values()].filter(x=>x.length===2);
const C=Array.from({length:3*(n-1)},(_,t)=>E.reduce((a,[i,j],p)=>a|((((G[i][Math.floor(t/3)]^G[j][Math.floor(t/3)])>>(t%3))&1)<<p),0)),want=(1<<E.length)-1;
const forced=[3,4,165,166],W=[3,4,78,90,165,166];
function lin(T){
 let R=[],u=want;
 for(let i of T){let v=C[i];while(v){let k=31-Math.clz32(v);if(R[k])v^=R[k];else{R[k]=v;break;}}}
 while(u){let k=31-Math.clz32(u);if(!R[k])return false;u^=R[k];}return true;
}
const robust=T=>T.every(e=>lin(T.filter(x=>x!==e)));

const buckets=new Map;for(let i=0;i<C.length;i++)if(C[i]&&!forced.includes(i)){if(!buckets.has(C[i]))buckets.set(C[i],[]);buckets.get(C[i]).push(i);}
const Z=C.map((c,i)=>i).filter(i=>C[i]&&!forced.includes(i));
console.log({witness:W.map(e=>lin(W.filter(x=>x!==e))),all:robust(C.map((_,i)=>i)),distinct:buckets.size,Z:Z.length});

function quotient(T){
 let R=[];for(let i of T){let u=C[i];while(u){let k=31-Math.clz32(u);if(!R[k]){R[k]=u;break;}u^=R[k];}}
 return v=>{for(let k=R.length-1;k>=0;k--)if(R[k]&&(v>>k&1))v^=R[k];return v;};
}

const t=3,red=quotient(forced.filter(x=>x!==t)),V=Z.map(i=>red(C[i])),tar=red(want),T=Z.length;
const by = new Map(), reps=[[],[],[],[],[],[]];let count=0;
for(let i=0;i<T;i++)for(let j=i+1;j<T;j++){
 const a=V[i]^V[j];if(a===tar)reps[2].push([i,j]);if(!by.has(a))by.set(a,[]);by.get(a).push([i,j]);
}
for(let i=0;i<T;i++)for(let j=i+1;j<T;j++)for(let k=j+1;k<T;k++){
 let a=V[i]^V[j]^V[k];if(a===tar)reps[3].push([i,j,k]);
 for(let [l,m] of by.get(a^tar)??[])if(k<l)reps[5].push([i,j,k,l,m]);
}
for(let [a,A] of by)for(let [i,j] of A)for(let [k,l] of by.get(a^tar)??[])if(j<k)reps[4].push([i,j,k,l]);

let keep=new Map();
for(let r=2;r<=4;r++)for(let B of reps[r]){
 function go(A,start){
  if(A.length===4){let t=forced.concat(A.map(i=>Z[i])).sort((x,y)=>x-y),key=t.join();
   if(!keep.has(key))keep.set(key,robust(t));return;}
  for(let i=start;i<T;i++)if(!A.includes(i))go(A.concat(i),i+1);
 }go(B,0);
}
function masks(T){
 let hit=[];for(let s=1;s<1<<T.length;s++){
  let x=0,n=0;for(let i=0;i<T.length;i++)if(s>>i&1){x^=C[T[i]];n++;}
  if(x===want)hit.push([s,n]);
 }return hit;
}
const sets=[...keep].filter(x=>x[1]).map(([k])=>k.split(",").map(Number));
let disjoint=0,stats={},union=new Map,D=[0,0,0,0];
for(let T of sets){
 let H=masks(T),m=H.some(([s,n])=>n===4&&H.some(([t,o])=>o===4&&!(s&t)));
 if(m)disjoint++;
 let a=T.reduce((a,e,j)=>Math.max(a,Math.min(...H.filter(([s])=>!(s>>j&1)).map(h=>h[1]))),0);
 stats[a]=(stats[a]||0)+1;
 for(let i of T)union.set(i,(union.get(i)||0)+1);
}
for(let i=0;i<C.length;i++){
 D[1]+=+(C[i]===want);
 for(let j=0;j<i;j++){
 D[2]+=+((C[i]^C[j])===want);
 for(let k=0;k<j;k++)D[3]+=+((C[i]^C[j]^C[k])===want);
 }}
console.log({examined:keep.size,count:sets.length,disjoint,stats,short:D,intersection:[...union].filter(([i,c])=>c===sets.length),union:union.size});

let Q=new Map,edges=[];
for(let T of sets){let H=masks(T);for(let [a,n] of H)if(n===4)for(let [b,m] of H)if(m===4&&a<b&&!(a&b)){
 const q=[a,b].map(z=>T.filter((_,i)=>z>>i&1));for(let P of q)Q.set(P.join(),P);edges.push(q);
}}
console.log({quartets:[...Q.values()],edges:edges.length});

if(sets.length!==36||edges.length!==36||keep.size!==102552||D.some(Boolean))throw Error("census");
```

## Minimum quadratic monomials

For the earlier six-tap support (3,4,78,90,165,166), exhaustive algebraic normal forms of degree at most two require two quadratic monomials if the loss is 3,4,165 or 166, and three if it is 78 or 90. At these minima the total monomial counts are four or five respectively, with two minimizers for every loss up to a constant. This prices the expanded XOR of monomials, not the AND count of a factored circuit. Append the following to the common initialization through the declaration of `W`.

```js
function quad(T){
 const n=T.length,N=1<<n;
 const Q=Array.from({length:N},(_,j)=>j).filter(j=>{let t=0;for(;j;j&=j-1)t++;return t>0&&t<=2;});
 const raw=i=>T.reduce((v,t,j)=>v|(((G[i][Math.floor(t/3)]>>(t%3))&1)<<j),0);
 const D=E.map(([a,b])=>{let u=raw(a),v=raw(b);return Q.reduce((s,x,j)=>s|((+((u&x)===x)^+((v&x)===x))<<j),0);});
 let h=[-1,-1],witness=[];
 for(let z=1;z<1<<Q.length;z++){
  let ok=D.every(a=>{let u=a&z,x=0;for(;u;u&=u-1)x^=1;return x;});if(!ok)continue;
  let a=Q.filter((_,j)=>z>>j&1).map(x=>T.filter((_,i)=>x>>i&1));
  let b=a.filter(x=>x.length===2).length;
  if(h[0]<0||b<h[0]||b===h[0]&&a.length<h[1]){h=[b,a.length];witness=[a];}
  else if(b===h[0]&&a.length===h[1])witness.push(a);
 }
 return {h,count:witness.length,witness:witness[0]};
}
console.log(W.map(i=>[i,quad(W.filter(j=>i!==j))]));

```
