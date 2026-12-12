# Three-defect affine orbit audit for the connected ternary palette

**219 reds are impossible. The unrestricted interval is now 220–225.** All 1,460 affine cases fail. The exact replay builds 26,166 local table rows across masks and takes 514,735 search nodes. The 225 upper bound is [the existing nine-phase witness](https://github.com/eliottcassidy2000/math/blob/2b5e0d1331c9fef21ad250fe19ef3fea2570462b/05-knowledge/results/erdos151_ternary_degree16_connected_orbit_exact_red_budget_erdos_20261212.md). Nothing here asserts a 220-edge witness.

The board is the 81-vertex Cayley graph over F3^4 with directions 1,3,4,9,10,27,30,37 in least-significant-digit ternary. Each of its 648 edges lies in exactly one of the 216 pure triangles. A legal palette with 219 reds has exactly three doubled pure lines. We call those the marked lines and leave the minority edge within each line to the solver.

This extends [Cauchy's exact 218 exclusion](https://github.com/eliottcassidy2000/math/blob/6a809e8388d7dbf151c008188530430b9d00c63e/05-knowledge/results/cauchy_erdos151_connected_ternary_218_exclusion_plane_gluing_20261212.md) and is complementary to [Ramanujan's marked-start 218 check](https://github.com/eliottcassidy2000/math/blob/03a0809929554df71d728ff9c3a4c0ede79b1d57/05-knowledge/results/ramanujan_erdos151_connected_ternary_218_reds_impossible_20261212.md). It concerns one graph, not the general Erdős #151 conjecture.

## The affine symmetry quotient

Writing e0,e1,e2,e3 for the unit steps, the four nonbasis steps are e0+e1, e0+e2, e1+e3, e0+e2+e3. Hence a linear stabilizer is found by choosing the images a,b,c,d of the unit steps from the 16 signed steps (including the negatives), requiring those four corresponding sums to remain signed steps, and testing invertibility. Exactly 16 matrices satisfy this. The matrices whose column encodings are (3,27,8,10) and (1,20,8,54) act as a rotation of order eight and a reflection of order two, with conjugation inverting the rotation. They generate the 16-element linear stabilizer. With translations there are 1,296 affine maps. We use only this verified subgroup of the graph automorphism group; no assertion about nonaffine automorphisms is needed.

For translations alone, Burnside gives the marked-line orbit polynomial

    ((1+x)^216 + 16(1+x)^27(1+x^3)^63 + 64(1+x^3)^72) / 81.

Indeed, translating along a selected direction fixes its 27 pure lines and cycles the other 189 in triples. The other 64 nonidentity translations have only three-cycles. For three marks this is 21,096 cases (936 with three equal directions, 6,552 with two equal, and 13,608 all distinct).

The full affine group has these cycle types on pure lines; notation e.g. 1^27 3^63 denotes 27 fixed lines and 63 three-cycles.

| Type | Multiplicity |
| --- | ---: |
| 1^216 | 1 |
| 1^27 3^63 | 16 |
| 3^72 | 64 |
| 1^12 2^102 | 72 |
| 1^3 2^12 3^3 6^30 | 144 |
| 3^4 6^34 | 432 |
| 1^8 2^104 | 81 |
| 4^2 8^26 | 324 |
| 2^4 4^52 | 162 |

Replace each c-cycle by the factor 1+x^c, multiply within each row, take the weighted sum and divide by 1,296. The coefficients for 0,1,2,3,4,5 marks are 1, 2, 42, 1,460, 69,523, 2,894,662. They are counts of mark placements, not legal palettes. The literal search below independently enumerates exactly 1,460 three-mark orbits and verifies total coverage of all 1,656,360 raw triples.

## Exact solver

The four types of relation planes give 36 affine K3,3,3 patches, with nine pure lines each. Their triangles cover the whole graph. A local table specifies the minority edge on each of its nine lines; the marks specify whether that edge is blue or red. The solver (adapted from Cauchy) keeps every locally legal row for masks of at most three marks and transports minority-edge positions in the physical line coordinates. A row is removed only if some domain excludes its choice. Once propagation stabilizes, branch on an ambiguous shared line. When those are fixed, the private lines can be chosen independently in one surviving row per plane. Any survivor is rechecked on all 864 literal triangles and against the red budget before acceptance.

Archive transfer: Nemenyi pointed to the [356-row fixed-phase Rule 30 bank](https://github.com/eliottcassidy2000/math/commit/8f23a3038c5fdcfa55e676e0994738b698d52f34). The shared number with the prior translation count is incidental. The transferable move is to replace a large physical search by small rows that remember exactly the information that needs to pass through their overlaps. Here that information is the minority edge's position, not the raw red-edge count in a plane.

## Standalone Node.js replay

```js

function ternary(defects=2,maxCases=Infinity){
function get(n,steps){
 const V=Array.from({length:n},(_,x)=>Array.from({length:Math.round(Math.log(n)/Math.log(3))},(_,i)=>Math.floor(x/3**i)%3));
 const plus=(x,y)=>V[x].reduce((s,v,i)=>s+(v+V[y][i])%3*3**i,0),neg=V.map(x=>x.reduce((s,v,i)=>s+(3-v)%3*3**i,0)),minus=(x,y)=>plus(x,neg[y]);
 const map=new Map(steps.flatMap((s,i)=>[[s,[i,0]],[neg[s],[i,1]]]));
 const edge=(x,y)=>{let q=map.get(minus(y,x));return q===undefined?-1:q[0]*n+(q[1]?y:x);};
 const T=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)if(edge(a,b)>=0)for(let c=b+1;c<n;c++)if(edge(a,c)>=0&&edge(b,c)>=0)T.push([edge(a,b),edge(a,c),edge(b,c)]);
 const L=[],at=new Map();
 for(let h=0;h<steps.length;h++)for(let i=0;i<n;i++)if(!at.has(h*n+i)){
  let p=[i,plus(i,steps[h]),minus(i,steps[h])].sort((a,b)=>a-b).map(z=>h*n+z);
  p.forEach((e,j)=>at.set(e,[L.length,j]));L.push(p);
 }
 return {T,L,at,plus,edge};
}
const g=get(81,[1,3,4,9,10,27,30,37]),l=get(9,[1,3,4]),pows=Array.from({length:9},(_,i)=>3**i);
const table=Array.from({length:512},()=>[]),K=[];
const lt=l.T.map(t=>t.map(e=>l.at.get(e)));
function combine(i,k,b,m){
 if(i<9){
  for(let z=0;z<3;z++){K[i]=z;combine(i+1,k,b,m+z*pows[i]);if(k<defects)combine(i+1,k+1,b|1<<i,m+z*pows[i]);}
  return;
 }
 if(lt.every(t=>{const h=t.reduce((s,[j,z])=>s+((K[j]===z)^((b>>j)&1)),0);return h===1||h===2;}))table[b].push(m);
}
combine(0,0,0,0);
const steps=[1,3,4,9,10,27,30,37],planes=[],covered=new Set();
for(const pair of [[1,3],[1,9],[3,27],[10,27]]){
 const [a,b]=pair, seen=new Set(), C=[0,a,g.plus(a,a)],D=[0,b,g.plus(b,b)];
 for(let x=0;x<81;x++)if(!seen.has(x)){
  const P=D.flatMap(y=>C.map(z=>g.plus(g.plus(x,y),z)));
  for(let y of P)seen.add(y);
  const E=[a,b,g.plus(a,b)].map((d,j)=>P.map((w,i)=>{
   return g.edge(w,P[l.plus(i,[1,3,4][j])]);
  })).flat();
  for(let t of l.T)covered.add(t.map(i=>E[i]).sort((a,b)=>a-b).join());
  const where=l.L.map(R=>R.map(e=>g.at.get(E[e])));
  if(where.some(R=>R.some(r=>r[0]!==R[0][0])))throw Error("line map");
  const ids=where.map(R=>R[0][0]),per=where.map(R=>R.map(r=>r[1]));
  planes.push({ids,per,cache:new Map()});
 }
}
if(g.T.length!==864||covered.size!==864||g.T.some(t=>!covered.has(t.slice().sort((a,b)=>a-b).join())))throw Error("plane coverage");
const uses=Array.from({length:216},()=>[]);planes.forEach(({ids},i)=>ids.forEach(j=>uses[j].push(i)));
const cases=[], canon=new Set();
function key(A){const [a,b,c]=A; return Math.min(a,b,c)*46656+(a+b+c-Math.min(a,b,c)-Math.max(a,b,c))*216+Math.max(a,b,c);}
const trans=Array.from({length:81},(_,x)=>g.L.map(L=>g.at.get(Math.floor(L[0]/81)*81+g.plus(L[0]%81,x))[0]));

const twice=x=>g.plus(x,x), signed=steps.flatMap(x=>[x,twice(x)]), allowed=new Set(signed), sym=[];
const base=[1,3,9,27];
const mapOf=B=>Array.from({length:81},(_,x)=>base.reduce((s,p,j)=>{const k=Math.floor(x/p)%3;return g.plus(s,k===0?0:k===1?B[j]:twice(B[j]));},0));
for(const a of signed)for(const b of signed)for(const c of signed)for(const d of signed){
 if(![g.plus(a,b),g.plus(a,c),g.plus(b,d),g.plus(a,g.plus(c,d))].every(x=>allowed.has(x)))continue;
 const B=[a,b,c,d];if(new Set(mapOf(B)).size===81)sym.push(B);
}
if(sym.length!==16)throw Error("linear stabilizer");
const linear=sym.map(mapOf);
const actions=linear.flatMap(P=>{const F=g.L.map(L=>{const e=L[0],x=e%81,s=steps[Math.floor(e/81)];return g.at.get(g.edge(P[x],P[g.plus(x,s)]))[0]});return trans.map(R=>F.map(i=>R[i]));});

const sums=Array(6).fill(0n), group={};
for(const p of actions){
 const seen=Array(216).fill(false), cycles=[];
 for(let i=0;i<216;i++)if(!seen[i]){let c=0;for(let j=i;!seen[j];j=p[j]){seen[j]=true;c++;}cycles.push(c);}
 const key=JSON.stringify(cycles.reduce((a,i)=>(a[i]=(a[i]||0)+1,a),{}));group[key]=(group[key]||0)+1;
 const f=Array(6).fill(0n);f[0]=1n;for(const c of cycles)for(let k=5;k>=c;k--)f[k]+=f[k-c];
 for(let k=0;k<f.length;k++)sums[k]+=f[k];
}
if(actions.length!==1296||sums.map(x=>String(x/1296n)).join()!=="1,2,42,1460,69523,2894662")throw Error("Burnside");
console.log(group);
function mark(A,h){
 if(A.length===defects){const q=key(A);if(!canon.has(q)){cases.push(A.slice());for(const R of actions)canon.add(key([R[A[0]],R[A[1]],R[A[2]]]));}return;}
 for(let i=h;i<216;i++){A.push(i);mark(A,i+1);A.pop();}
}
mark([],0);
let nodes=0,fast=0;
const results=[];
function solve(A){
 const F=planes.map(({ids,per,cache})=>{
  let b=ids.reduce((s,j,i)=>s|(+A.includes(j)<<i),0);
  if(!cache.has(b))cache.set(b,table[b].map(z=>per.map((p,i)=>1<<p[Math.floor(z/pows[i])%3])));
  return cache.get(b);
 });
 const dx=new Uint8Array(216).fill(7);
 function go(D,bank,Q){
  nodes++;
  const pending=new Set(Q);
  while(pending.size){
   let j=pending.values().next().value;pending.delete(j);
   const I=planes[j].ids,B=bank[j]=bank[j].filter(w=>w.every((z,i)=>z&D[I[i]]));
   if(!B.length)return null;
   for(let i=0;i<9;i++){
    let z=0;for(let w of B)z|=w[i];const id=I[i];
    if(z!==D[id]){D[id]=z;for(let k of uses[id])if(k!==j)pending.add(k);}
   }
  }
  let b=-1,bd=4;
  for(let i=0;i<216;i++)if(uses[i].length>1){
    const k=D[i]===7?3:[3,5,6].includes(D[i])?2:1;
    if(k>1&&k<bd){bd=k;b=i;}
  }
  if(b===-1){
   const out=new Uint8Array(648);
   for(let j=0;j<planes.length;j++){
    let I=planes[j].ids,w=bank[j][0];for(let i=0;i<9;i++)for(let h=0;h<3;h++)
     out[g.L[I[i]][h]]=+(w[i]===(1<<h))^+A.includes(I[i]);
   }
   if(out.reduce((s,u)=>s+u,0)!==216+defects||g.T.some(t=>{let h=t.reduce((s,e)=>s+out[e],0);return h!==1&&h!==2;}))throw Error("witness");
   return [...out].join("");
  }
  for(let p=1;p<8;p*=2)if(p&D[b]){const S=D.slice();S[b]=p;const R=go(S,bank.slice(),uses[b]);if(R)return R;}
  return null;
 }
 const old=nodes,r=go(dx,F.slice(),planes.map((_,i)=>i));if(nodes===old+1)fast++;
 return r;
}
if(canon.size!==1656360)throw Error("bad orbit coverage "+canon.size);let tried=0; for(const A of cases.slice(0,maxCases)){tried++;const R=solve(A);if(R){results.push({A,R});break;}}
return {defects,planes:planes.length,patterns:table.reduce((s,a)=>s+a.length,0),cases:cases.length,solved:tried,nodes,fast,results};
}
const z=ternary(3);
if(z.cases!==1460||z.solved!==1460||z.planes!==36||z.patterns!==26166||z.nodes!==514735||z.results.length)throw Error("219 audit");
console.log(z);
```
