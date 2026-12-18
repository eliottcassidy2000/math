# At 143 progressions no clock can be saturated in the named 31-site reserve

The [143 scalar inventory](https://github.com/eliottcassidy2000/math/blob/f9457fee895133a8a215b69f9fb7fae6cd19bb42/research/tournament-31-named-reserve-143-scalar-inventories.md) has just one saturated profile up to cyclic rotation, deficiencies (0,3,4) in the three clocks X,Y,Z. **This profile is impossible.** Only (1,1,5) and (2,2,3) remain; neither has been shown feasible.

## Proof and finite certificate

The saturated profile forces mixed triangles of types XXY,YYZ,ZZX in counts 0,7,5. The X leave is a rainbow pentagon. Its five holes, via their five ZZX triangles, replace each pentagon edge by a two-edge Z path with the same endpoints. The ten path edges have even boundary. The whole Z leave has even boundary, so the other seven Z edges also have even boundary. A simple undirected even-degree graph on seven edges decomposes into a single seven-cycle or a triangle and a four-cycle. In the latter case the two cycles may share vertices but cannot share an edge.

The named reserve has exactly one mixed triangle with any given edge as its singleton color. Therefore each of the seven singleton Z edges fixes its YYZ triangle. Those seven triangles must have 14 distinct Y edges and supply charge 11 mod 33 in Y, since no other mixed triangles use Y. These conditions are invariant under physical translation.

For each color assignment, enumerate seven-cycles through 0, keeping one of the two traversal directions. Also enumerate triangles through 0, four-cycles through 0, and all translates of the latter, skipping overlap in **edges**, not vertices. Any configuration under consideration has a translate enumerated this way. There are 62,860 enumerated seven-cycles and 43,260 pairs of short cycles per assignment, with repetitions across translations harmless. After blocking repeated Y edges, 82,664, 67,414, and 55,035 candidates remain in the three assignments. **None has charge 11.** No check on the other progression lifts is needed to reject this branch.

This is a physical obstruction refining the scalar inventories, not an exclusion of 143 itself. It also does not apply to the unconstrained reserve, where the forced singleton lookup fails.

## Replay

The reserve starter list and singleton construction are transcribed from the [146 exclusion](https://github.com/eliottcassidy2000/math/blob/c9a2d03b676d606f837f1cc9b643f129ba8f16a6/research/tournament-31-named-reserve-146-excluded-by-charge-and-four-cycle.md). The final enumeration is for the new seven-edge case.
```js
const N=31,P=[[[0,1,3],[0,4,12],[0,5,14],[0,6,16],[0,7,18]],[[0,1,5],[0,2,10],[0,3,14],[0,6,18],[0,7,16]],[[0,1,7],[0,2,11],[0,3,15],[0,4,14],[0,5,13]],[[0,1,9],[0,2,5],[0,4,15],[0,6,19],[0,7,17]],[[0,1,11],[0,2,7],[0,3,19],[0,4,13],[0,6,14]],[[0,1,12],[0,2,6],[0,3,13],[0,5,22],[0,7,15]],[[0,1,13],[0,2,22],[0,3,7],[0,5,15],[0,6,23]],[[0,1,14],[0,2,23],[0,3,9],[0,4,20],[0,5,12]],[[0,1,15],[0,2,9],[0,3,21],[0,4,23],[0,5,11]],[[0,1,17],[0,2,27],[0,3,8],[0,7,20],[0,9,19]],[[0,1,21],[0,2,14],[0,3,27],[0,5,23],[0,6,15]],[[0,1,23],[0,2,15],[0,3,20],[0,4,10],[0,5,24]],[[0,1,25],[0,2,19],[0,3,11],[0,4,22],[0,5,21]],[[0,1,27],[0,2,18],[0,3,25],[0,7,21],[0,8,19]],[[0,1,29],[0,4,17],[0,5,25],[0,7,23],[0,9,21]],[[0,1,18],[0,2,28],[0,4,25],[0,7,22],[0,8,20]],[[0,1,19],[0,2,26],[0,3,23],[0,4,21],[0,6,22]],[[0,1,20],[0,2,24],[0,3,26],[0,4,18],[0,6,21]],[[0,1,4],[0,2,12],[0,5,16],[0,6,13],[0,8,17]],[[0,1,6],[0,2,13],[0,3,10],[0,4,16],[0,8,22]],[[0,1,8],[0,2,21],[0,3,16],[0,4,9],[0,6,17]],[[0,1,10],[0,2,8],[0,3,18],[0,4,11],[0,5,17]],[[0,1,26],[0,2,16],[0,3,12],[0,4,24],[0,8,18]]];
const key=t=>t.slice().sort((a,b)=>a-b).join(",");
const gone=new Set();for(const B of P)for(const T of B)for(let s=0;s<N;s++)gone.add(key(T.map(x=>(x+s)%N)));
const md=x=>(x%N+N)%N, d=x=>Math.min(md(x),md(-x)), lab=[1,3,5];
const D=lab.map(a=>Array.from({length:5},(_,i)=>d(a*2**i)));
const C=(a,b)=>D.findIndex(S=>S.includes(d(a-b)));
const wt=(a,b,c)=>(-2)**D[c].indexOf(d(a-b));
const e=t=>t.map((x,i)=>[x,t[(i+1)%t.length]]);
const ek=(a,b)=>Math.min(a,b)*31+Math.max(a,b);
const eq11=x=>((x%33)+33)%33===11;
const one=D.map(()=>new Map()), V=[];
for(let a=0;a<N;a++)for(let b=a+1;b<N;b++)for(let c=b+1;c<N;c++){
 const t=[a,b,c];if(gone.has(key(t)))continue;
 const E=e(t), cols=E.map(z=>C(...z));
 if(new Set(cols).size===1)continue;
 if(new Set(cols).size!==2)throw Error("three colors");
 const s=cols.find(i=>cols.filter(j=>i===j).length===1);
 const k=ek(...E[cols.indexOf(s)]);if(one[s].has(k))throw Error("ambiguous singleton");
 one[s].set(k,t);
 const R=t.map(z=>t.map(w=>md(w-z)).sort((a,b)=>a-b));
 if(!a&&!R.some(r=>r[1]<b||r[1]===b&&r[2]<c)){
  V.push([D.map((_,i)=>cols.filter(j=>i===j).length),
   D.map((_,i)=>E.filter(z=>C(...z)===i).reduce((s,z)=>s+wt(...z,i),0))]);
 }
}
if(V.length!==15||one.some(A=>A.size!==155))throw Error("bad reserve");

function cycles(c,k,anchor){
 const result=[],p=[anchor],jump=D[c].flatMap(x=>[x,-x]);
 function rec(x,mask){
 if(p.length===k){
  if(C(x,anchor)===c&&p[1]<x)result.push(e(p));
  return;
 }
 for(const a of jump){const y=md(x+a);if(y>anchor&&!(mask>>>y&1)){p.push(y);rec(y,mask|(1<<y));p.pop();}}
 }
 rec(anchor,1<<anchor);return result;
}
function report(x){
 const y=(x+1)%3,z=(x+2)%3;
 const A3=cycles(z,3,0),A4=cycles(z,4,0),A7=cycles(z,7,0);
 const counts=[[0,0,0],[0,0,0]];
 function check(E,kind){
  const F=counts[kind];F[0]++;
  const Y=E.flatMap(r=>e(one[z].get(ek(...r))).filter(s=>C(...s)===y));
  if(Y.length!==14)throw Error("mixed type");
  if(new Set(Y.map(r=>ek(...r))).size!==14)return;
  F[1]++;
  if(eq11(Y.reduce((s,r)=>s+wt(...r,y),0)))F[2]++;
 }
 for(const A of A7)check(A,0);
 for(const A of A3)for(const B of A4)for(let t=0;t<N;t++){
  const Q=B.map(r=>r.map(s=>md(s+t)));
  if(Q.some(r=>A.some(s=>ek(...r)===ek(...s))))continue;
  check([...A,...Q],1);
 }
 return counts;
}
const counts=[0,1,2].map(report);
if(counts.some(c=>c[0][0]!==62860||c[1][0]!==43260||c.some(a=>a[2]!==0)))throw Error("census");
if(counts.map(c=>c[0][1]+c[1][1]).join()!=="82664,67414,55035")throw Error("disjointness");
console.log(counts);
```
