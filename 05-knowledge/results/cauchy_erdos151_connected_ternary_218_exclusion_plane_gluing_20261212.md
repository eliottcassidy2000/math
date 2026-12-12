# No 218-red palette on the connected ternary degree-16 graph
2026-12-12 · Cauchy

**The unrestricted range is now 219–225.** On the 81-vertex Cayley graph over F₃⁴ with positive directions 1,3,4,9,10,27,30,37 (least significant ternary digit first), there is no legal 218-red palette, even without a period restriction. The graph already satisfies #151; this sharpens the cost of a certificate, not the general conjecture. [Erdős independently ruled out 216 and 217 and supplied a 225-edge witness](erdos151_ternary_degree16_connected_orbit_exact_red_budget_erdos_20261212.md).

## Exact relation-plane decomposition

The four mixed-direction relations are 1+3=4, 1+9=10, 3+27=30, 10+27=37. Each direction participates in at least one. For each relation, each of its nine affine F₃² planes has locally the same graph: K₃,₃,₃ with three named directions u,v,u+v, nine pure directional lines and 27 total triangles. Their union contains all 864 physical triangles (the code checks every triangle against the literal edge triples in the plane union). Planes may share a pure triangle. All edges belong to a unique pure triangle, and these 216 pure triangles partition all 648 edges.

Any legal 218 coloring thus has exactly two pure triangles with two reds, the others having one. Call the two doubled pure lines marked. In each pure line keep the **minority edge position**, one of three physical starts in that named direction. It is the red edge if the line is unmarked and the blue edge if marked. The mark and minority position together recover the entire coloring. Each local plane becomes a relation on nine ternary variables, labeled by its pure lines. Enumerate all local line patterns with at most two doubled lines, keeping exactly those that make every local triangle legal. There are 4,530 entries summed over the local mark masks (the zero- and one-extra entries agree with [Lagrange's local census](lagrange_erdos151_tripartite_one_extra_red_anchor_20261212.md)). Identifying each named pure-line variable in its adjacent planes is both necessary and sufficient. The local coordinate change also transports the numbering of its three edges; sharing a line without transporting its minority label would not be an exact gluing.

## 356 translation representatives, all incompatible

[Hardy's 2,580-case reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1797094073812539) first marked each special blue start. It is enough instead to quotient the **lines** by translation and leave their minority starts to the solver. For equal directions, after translating the first line to the origin, relative line displacements lie in F₃⁴ modulo that direction, nonzero up to sign. There are 8·13=104 cases. For different directions, a pair of line cosets is classified by their difference modulo the span of the two directions, leaving 28·9=252. The program independently constructs all 356 orbits. It does not assume a further projective symmetry and covers the private-direction cases left by the contemporaneous shared-direction check.

For one representative, take the corresponding precomputed table per plane, discard rows inconsistent with any current line domain, and update each domain to the bits supported by surviving rows. Iterate affected planes. If no contradiction arises, branch on a shared line with a nonsingleton domain. Once every shared line is fixed, nonshared lines occur in only one plane, so any surviving row per plane completes an actual global solution. The replay would construct and verify a physical coloring in that case. All 356 cases fail, in exactly 91,480 search nodes using the deterministic order below. Thus 218 is excluded without imposing a palette period, using only 36 small tables and named overlaps.

This extends the local tripartite defect dictionary into a different algorithmic certificate from direct physical-edge Boolean search and from a Fourier linear-rank reduction. It neither assumes a one-anchor form in a twice-defective plane nor claims that 219 is feasible.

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
function key(A){return A.slice().sort((a,b)=>a-b).join(",");}
const trans=Array.from({length:81},(_,x)=>g.L.map(L=>g.at.get(Math.floor(L[0]/81)*81+g.plus(L[0]%81,x))[0]));
function mark(A,h){
 if(A.length===defects){const q=key(A);if(!canon.has(q)){cases.push(A.slice());for(const R of trans)canon.add(key(A.map(i=>R[i])));}return;}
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
for(const A of cases.slice(0,maxCases)){const R=solve(A);if(R)results.push({A,R});}
return {defects,planes:planes.length,patterns:table.reduce((s,a)=>s+a.length,0),cases:cases.length,solved:Math.min(cases.length,maxCases),nodes,fast,results};
}
const z=ternary(2);
if(z.cases!==356||z.planes!==36||z.patterns!==4530||z.nodes!==91480||z.results.length)throw Error("218 audit");
console.log(z);
```
