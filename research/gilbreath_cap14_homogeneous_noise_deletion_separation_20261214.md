# Homogeneous cap-14 suffix coding: flips, erasures, and deletions differ

Use the [homogeneous predecessor card](https://github.com/eliottcassidy2000/abstract-structures/blob/e1135a1ab4c3d2be8299e0983a93e41a2ab81250/abstract-concepts/gilbreath-homogeneous-extension-removes-suffix-collisions.md) to restrict to the 18 wheel-admissible, 59-label cap-14 mode-2 shapes. Encode the tail after dropping the oldest gap by adjacent-XOR (Rule 90 on compressed addresses, depth 0 being the 57 half-gap parity bits). The code target here is the entire original shape, including the old gap. This differs from [recovering a yes/no decision using noisy auxiliary taps](https://github.com/eliottcassidy2000/abstract-structures/blob/b651ec8847b4a7e29f831149d9cb036b8f35ef3d/cards/marked-ray-escape/gilbreath-suffix-decision-blind-bit-and-gap-errors.md).

| Required minimum Hamming distance | Shortest contiguous width at any depth | Deepest viable row |
|---:|---:|---:|
|1|7|45|
|2|10|45|
|3|13|43|
|4|16|39|
|5|19|29|
|6|25|29|
|7|27|29|
|8|impossible|none|

Thus one, two, and three unflagged flips with no checksum require widths 13, 19, 27. With one reliable checksum bit from the underlying shape, a single flip needs only **nine** contiguous cells, reaching depth 45 (offset 0, 1, or 2). The graph joins shapes whose noisy words can coincide, i.e. with readouts at distance at most two. A reliable bit can break those ties exactly when the graph is bipartite. The checksum is not assumed computable from the noisy readout.

**One unflagged compacted deletion cannot be corrected at any single depth, even using the entire row.** Two words are confusable iff their one-deletion descendant sets intersect. Moreover this failure passes from a row to *every* common-address crop: when deletion addresses are p≤q, the words agree outside [p,q] and are aligned with a one-cell shift inside it. Restricting to the intersection with the crop, erase the first cell of the shifted segment in one word and the last in the other. If the intersection is empty the crop words already agree. Exchange the words for p>q. The code therefore corrects up to three flips on the right row but cannot correct even one deletion on any single row.

## Exact replay
Prepend `shapes()` and its prime table from [the pinned shape census](https://github.com/eliottcassidy2000/math/blob/b5374810e8920e5149e7a96c9464f549cf8cf60b/research/replay_gilbreath_cap14_tap_conflict_graph_20261214.js), stopping before `const S=shapes()`.

```js
const S=shapes(), check=b=>{if(!b)throw Error("certificate")};
const G=S[59].map(w=>w.slice(2).map((x,i)=>(x-w[i+1])/2));
let W=G.map(g=>g.map(x=>x&1));
const best=Array(8).fill(Infinity), deep=Array(8).fill(-1);
let one=Infinity, oneDeep=-1, last=[];
check(W.length===18);
for(let d=0;W[0].length;d++){
 const n=W[0].length, P=[], V=new Set;
 let collide=false;
 W.forEach((a,i)=>{
  const s=a.join(""), C=new Set();
  for(let p=0;p<n;p++)C.add(s.slice(0,p)+s.slice(p+1));
  if([...C].some(q=>V.has(q)))collide=true;
  C.forEach(q=>V.add(q));
  for(let j=i+1;j<W.length;j++){
   const z=[0];a.forEach((v,p)=>z.push(z.at(-1)+(v^W[j][p])));
   P.push([i,j,z]);
  }
 });
 check(collide);
 for(let k=1;k<=n;k++) for(let j=0;j+k<=n;j++){
  let m=Infinity;const A=W.map(()=>[]);
  for(const [a,b,z] of P){
   const v=z[j+k]-z[j];m=Math.min(m,v);
   if(v<=2){A[a].push(b);A[b].push(a)}
  }
  check(m<=7);
  for(let t=1;t<=m;t++){best[t]=Math.min(best[t],k);deep[t]=d;}
  let bip=true;const C=[];
  for(let i=0;i<A.length;i++)if(C[i]===undefined){
   C[i]=0;const stack=[i];
   for(const u of stack)for(const v of A[u]){
    if(C[v]===undefined){C[v]=1-C[u];stack.push(v);}
    else if(C[u]===C[v])bip=false;
   }
  }
  if(bip){one=Math.min(one,k);oneDeep=d;if(k===9&&d===45)last.push(j);}
 }
 W=W.map(r=>r.slice(1).map((v,i)=>v^r[i]));
}
check(best.slice(1).join()==="7,10,13,16,19,25,27");
check(deep.slice(1).join()==="45,45,43,39,29,29,29");
check(one===9&&oneDeep===45&&last.join()==="0,1,2");
```

The computation does not imply prime occurrence or any bound at the prime-2 wall.

## Addendum: one reliable bit rescues compacted deletion

Replace the Hamming conflict graph with the graph joining deletion-descendant sets that intersect. This graph can be colored with one reliable bit on a shortest width **8**, uniquely at depth **43**, offset **6**. The deepest valid chart is depth **47**, offset **0**, all ten cells. With a reliable bit, deletion thus costs *less* than a flip in this finite channel, despite being impossible without a reliable bit. The checksum must be supplied separately and itself remain intact.

After the same enumerator, append:

```js
const S=shapes(), G=S[59].map(w=>w.slice(2).map((x,i)=>(x-w[i+1])/2));

let w=G.map(g=>g.map(x=>x&1)), best=Infinity, opt=[],deep=-1, good=[];
function isBip(A){
 const c=[];for(let i=0;i<A.length;i++)if(c[i]===undefined){
  c[i]=0;const q=[i];
  for(const u of q)for(const v of A[u]){if(c[v]===undefined){c[v]=1-c[u];q.push(v)}else if(c[v]===c[u])return false;}
 }
 return true;
}
for(let d=0;w[0].length;d++){

 const n=w[0].length;
 for(let k=3;k<=n;k++)for(let j=0;j+k<=n;j++){
  const A=w.map(()=>[]), B=new Map();
  w.forEach((r,i)=>{
   const u=r.slice(j,j+k).join(""), a=new Set;
   for(let t=0;t<k;t++)a.add(u.slice(0,t)+u.slice(t+1));
   for(const v of a){
    const b=B.get(v)??[];
    for(const h of b){A[i].push(h);A[h].push(i)}
    b.push(i);B.set(v,b);
   }
  });
  if(!isBip(A))continue;
  if(k<best){best=k;opt=[]}if(k===best)opt.push([d,j,A]);
  if(d>deep){deep=d;good=[]}if(d===deep)good.push([k,j]);
 }
 w=w.map(r=>r.slice(1).map((x,i)=>x^r[i]));
}
if(best!==8||deep!==47||JSON.stringify(opt.map(x=>x.slice(0,2)))!=="[[43,6]]"||JSON.stringify(good)!=="[[10,0]]")throw Error("deletion checksum");
```
