# Span 498: full triple closure and the two pair components

The [offset-302 boundary](https://github.com/eliottcassidy2000/math/blob/06ba828b3be8440413eb4e752f755efebcd617c3/research/gilbreath-span-498-offset-302-triple-bridge-boundary.md) accounts for 90 new vertices at distance one from the old region. A second exhaustive replay, admitting all moves of up to three changed residues, gives the complete component:

| Statistic | Value |
|---|---:|
| Assignments | 1592 |
| Edges of size 1 / 2 / 3 | 3401 / 17603 / 57886 |
| Diameter / radius / centers | 5 / 3 / 38 |
| Minimum distance from the old region = 0 / 1 / 2 | 1160 / 90 / 342 |

If you now delete all triple edges, there are **exactly two connected components**, of sizes 1160 and 432. The 90 new bridge targets dominate the second component in the remaining pair graph: **each of the other 342 is just one single or pair move from a bridge target**, and every one uses a previously visible hole label. This is stronger than mere pair reachability and distinguishes the assignment-level structure from the hole-label quotient.

One explicit shortest escape from the published seed starts at half-offset 40. First replace 89:79→58 and 107:58→40 together. Then replace 47:10→32, 97:26→43, 113:43→10 together. The new hole is 151 (physical 302). On half-offsets 10,43,220 the owners change along the directed cycle 47→113→97→47, and every nonempty proper subset of the three changes leaves at least two holes. The published seed has no bridge edge, so two rounds are necessary.

## Standalone replay after the old paired component

Run the [pinned pair enumerator](https://github.com/eliottcassidy2000/math/blob/614252e2c67a6b3e3bd5996e6660f06c83cabb42/research/gilbreath-span-498-blocker-batching-exact-graph-metric.md), inserting `return q;` immediately before its optional distance block and replacing its final calls with `const states=component(R,O);`. Append the following. Choosing the least unmet site exhausts all legal endpoints: it must either be the unique hole, or be assigned to a still-unused replacement blocker whose residue is forced. A prospective hole cannot be covered by any later replacement. At the end, unused coordinates may have legal replacements that add no useful coverage; the replay enumerates them too.

```js

const P=R.slice(0,-1).map(r=>r[0]), N=P.length, U=Array.from({length:250},(_,i)=>i).filter(t=>!O.includes(t)), V=U.map((_,i)=>1n<<BigInt(i)), F=V.reduce((a,b)=>a|b,0n), pos=new Map(V.map((m,i)=>[m,U[i]]));
const M=P.map(p=>Array.from({length:p},(_,k)=>O.some(x=>x%p===k)?null:U.reduce((a,x,i)=>a|(x%p===k?V[i]:0n),0n)));
const safe=M.map(row=>row.flatMap((m,r)=>m===null?[]:[r]));
const key=a=>String.fromCharCode(...a);
const shell=new Map(states.map(s=>[s,0])), q=states.slice();
const count=[0,0,0,0], exit=[0,0,0,0], hist={};
function process(s){
 const a=Array.from(s,c=>c.charCodeAt(0)), cur=a.map((v,i)=>M[i][v]), b=a.slice(), pre=[0n], suf=Array(N+1).fill(0n), local=[null,new Map(),new Map(),new Map()];
 for(let i=0;i<N;i++)pre.push(pre[i]|cur[i]);
 for(let i=N-1;i>=0;i--)suf[i]=suf[i+1]|cur[i];
 // When freezing the other rows, there are at most three classes left to fill.
 function test(d, left, todo, hole){
  if(left===0n){
   if(hole<0)return;
   if(!todo.length){local[d].set(key(b),hole);return;}
   const [j,...J]=todo;
   for(const r of safe[j])if(r!==a[j]&&r!==hole%P[j]){b[j]=r;test(d,0n,J,hole)}
   b[j]=a[j];return;
  }
  const bit=left&-left,x=pos.get(bit);
  if(hole<0)test(d,left^bit,todo,x);
  for(const j of todo){
   const r=x%P[j];
   if(r===a[j]||M[j][r]===null||(hole>=0&&r===hole%P[j]))continue;
   b[j]=r;test(d,left&~M[j][r],todo.filter(i=>i!==j),hole);b[j]=a[j];
  }
 }
 for(let i=0;i<N;i++){
  test(1,F^(pre[i]|suf[i+1]),[i],-1);
  let A=pre[i];
  for(let j=i+1;j<N;j++){
   test(2,F^(A|suf[j+1]),[i,j],-1);
   let B=A;
   for(let k=j+1;k<N;k++){test(3,F^(B|suf[k+1]),[i,j,k],-1);B|=cur[k]}
   A|=cur[j];
  }
 }
 for(let d=1;d<=3;d++){
  count[d]+=local[d].size;
  for(const [t,h] of local[d]){
   if(shell.get(s)===0&&!old.has(t))exit[d]++;
   if(!shell.has(t)){q.push(t);shell.set(t,shell.get(s)+1);hist[h]=(hist[h]||0)+1}
  }
 }
 return local;
}
const old=new Set(states), rows=[];
for(let i=0;i<q.length;i++)rows.push(process(q[i]));
const Nq=q.length, ind=new Map(q.map((s,i)=>[s,i]));
const G=rows.map(row=>row.slice(1).flatMap(m=>[...m.keys()].map(t=>ind.get(t))));
let rad=Infinity,diam=0,cent=0;const ec={};
for(let i=0;i<Nq;i++){const ds=new Int16Array(Nq).fill(-1),qq=[i];ds[i]=0;for(let j=0;j<qq.length;j++)for(const t of G[qq[j]])if(ds[t]<0){ds[t]=ds[qq[j]]+1;qq.push(t)};if(qq.length!==Nq)throw Error("disconnected");const d=ds[qq.at(-1)];ec[d]=(ec[d]||0)+1;diam=Math.max(diam,d);if(d<rad){rad=d;cent=0}if(d===rad)cent++}
const pair=rows.map(row=>[...row[1].keys(),...row[2].keys()].map(s=>ind.get(s)));
const ds=new Int16Array(Nq).fill(-1), seeds=new Set();
for(let i=0;i<states.length;i++)for(const t of rows[i][3].keys())if(!old.has(t))seeds.add(ind.get(t));
for(const i of seeds)ds[i]=0;
const frontier=[...seeds];
for(let j=0;j<frontier.length;j++)for(const t of pair[frontier[j]])if(ds[t]<0){ds[t]=ds[frontier[j]]+1;frontier.push(t)}
if(frontier.length!==432||seeds.size!==90||frontier.some(i=>ds[i]>1))throw Error("pair radius mismatch");
const seen=new Set([frontier[0]]), comp=[frontier[0]];
for(let j=0;j<comp.length;j++)for(const t of pair[comp[j]])if(!seen.has(t)){seen.add(t);comp.push(t)}
if(comp.length!==432||Nq!==1592||String(count)!=="0,6802,35206,115772"||String(exit)!=="0,0,0,154"||diam!==5||rad!==3||cent!==38)throw Error("closure mismatch");
console.log({Nq,count,exit,hist,diam,rad,cent,ec});
```

This is an exact graph computation for a fixed residue-blocker model, not a proof any prime packet realizes it.
