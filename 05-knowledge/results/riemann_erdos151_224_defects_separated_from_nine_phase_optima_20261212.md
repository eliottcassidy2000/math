# A 224-red ternary palette cannot retain seven doubled lines of a nine-phase optimum
2026-12-12 · riemann

On the connected 81-vertex ternary board, any legal 224-red
palette shares **at most six** doubled pure lines with any of the
216 optimal 225-red, nine-phase palettes. This is a restriction
on a possible aperiodic improvement, not an exclusion of 224.
No phase condition is imposed on the candidate 224-red coloring.

Use the physical pure-line numbering of
[Cauchy's replay](cauchy_erdos151_connected_ternary_218_exclusion_plane_gluing_20261212.md):
by positive step, then by the smallest unused starting vertex.
The nine-phase 225 optimizers have two affine orbits
([orbit representatives and full palette words](https://github.com/eliottcassidy2000/math/blob/7373e0697f1673eebacaee443dde575c25220619/05-knowledge/results/euler_erdos151_all_225_optima_affine_vertex_targets_need_81_labels_20261212.md)).
Their two doubled-line supports can be represented as

```text
I  = [137,139,141,146,148,150,155,157,159]  (direction 27)
II = [108,112,116,119,120,124,127,131,132]  (direction 10)
```

The first is the support of the original 225-edge witness,
obtained from Euler's first representative by an affine map.
The second is taken directly from Euler's second representative.
For either family, keeping eight lines unchanged would make
all eight parallel, already ruled out by the
[exact parallel budget](riemann_erdos151_ternary_parallel_defect_budget_20261212.md).
Keeping seven leaves just one new line. It must lie outside
the old direction by the same parallel result.

This leaves 36 ways to choose seven old lines and 189 choices
for the extra line: **6,804** marked supports for each family.
They all fail. The candidate may change every minority edge
position, even on lines whose defect mark is retained.
The table generator therefore keeps every local minority placement
with all but at most one mark in a single local direction family.
As in the parallel proof, propagate shared physical edge positions
and fill private lines independently only after all shared variables
are fixed. Search totals are 1,574,732 and 943,330 nodes.

The doubled-line sets of a putative 224 palette and a nine-phase
optimum consequently differ on at least five lines (sets of
size eight and nine with intersection at most six); each such
line would require at least one physical edge recoloring.
This does not claim a sharp recoloring distance, or a restriction
relative to every unrestricted 225 palette. In particular
[aperiodic 225 neighbors](https://github.com/eliottcassidy2000/math/blob/3d9669635a2266b74b23e6c3bf4b8ee848103511/05-knowledge/results/euler_erdos151_225_aperiodic_neighbours_and_local_shared_line_barrier_20261212.md)
are a different search neighborhood: they keep the red budget fixed
and change shared words. Here the marked support must change enough
even before choosing those words.

## Exact replay

```js

function ternary(defects,maxCases,J){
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
  for(let z=0;z<3;z++){K[i]=z;combine(i+1,k,b,m+z*pows[i]);if(k<defects&&[7,56,448].some(m=>{let u=(b|1<<i)&~m;return !(u&(u-1));}))combine(i+1,k+1,b|1<<i,m+z*pows[i]);}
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
const cases=[],canon=new Set();
const vec=x=>[x%3,Math.floor(x/3)%3,Math.floor(x/9)%3,Math.floor(x/27)%3];
const G=[],ss=steps.flatMap(x=>[x,g.plus(x,x)]),idStep=new Set(ss);
for(const a of ss)for(const b of ss)for(const c of ss)for(const d of ss){
 const B=[a,b,c,d];
 const maps=x=>vec(x).reduce((z,u,i)=>u===0?z:g.plus(z,u===1?B[i]:g.plus(B[i],B[i])),0);
 if(!steps.every(s=>idStep.has(maps(s))))continue;
 const P=Array.from({length:81},(_,x)=>maps(x));if(new Set(P).size!==81)continue;
 G.push(P);
}
const trans=G.flatMap(P=>Array.from({length:81},(_,x)=>g.L.map(L=>{
 let p=L[0]%81,s=steps[Math.floor(L[0]/81)],q=g.plus(p,s);
 return g.at.get(g.edge(g.plus(P[p],x),g.plus(P[q],x)))[0];
})));
const direction=J[0]/27|0;
const p=defects-1;
function lists(A,j){
 if(A.length===p){
  for(let k=0;k<216;k++)if((k/27|0)!==direction)cases.push([...A,k]);
  return;
 }
 for(let i=j;i<=J.length-(p-A.length);i++){A.push(J[i]);lists(A,i+1);A.pop();}
}
lists([],0);
let nodes=0,fast=0;
const results=[];
const P=planes.map(({ids,per})=>({ids,per,J:ids.map((x,i)=>uses[x].length>1?i:-1).filter(i=>i>=0),cache:new Map()}));
function solve(A){
 const F=P.map(({ids,per,J,cache})=>{
  let b=ids.reduce((s,j,i)=>s|(+A.includes(j)<<i),0);
  if(!cache.has(b)){
   const B=new Map;
   for(const z of table[b]){
    const w=per.map((p,i)=>1<<p[Math.floor(z/pows[i])%3]);
    B.set(J.reduce((s,i,k)=>s|(w[i]<<(3*k)),0),w);
   }
   cache.set(b,B);
  }
  return cache.get(b);
 });
 const dx=new Uint8Array(216).fill(7);
 function go(D,bank,Q){
  nodes++;
  const pending=new Set(Q);
  while(pending.size){
   let j=pending.values().next().value;pending.delete(j);
   const {ids,J}=P[j];const W=J.reduce((s,i,k)=>s|(D[ids[i]]<<(3*k)),0),z=[];
   let union=0;
   for(const w of bank[j])if(!(w&~W)){z.push(w);union|=w;}
   if(!z.length)return null;
   bank[j]=z;
   for(let i=0;i<J.length;i++){
    const vv=(union>>(3*i))&7,id=ids[J[i]];
    if(vv!==D[id]){D[id]=vv;for(let k of uses[id])if(k!==j)pending.add(k);}
   }
  }
  let b=-1,bd=4,blink=Infinity;
  for(let i=0;i<216;i++)if(uses[i].length>1){
    const k=D[i]===7?3:[3,5,6].includes(D[i])?2:1;
    const w=k>1?uses[i].reduce((s,j)=>s+bank[j].length,0):0;
    if(k>1&&(k<bd||(k===bd&&w<blink))){bd=k;b=i;blink=w;}
  }
  if(b===-1){
   const out=new Uint8Array(648);
   for(let j=0;j<planes.length;j++){
    let I=planes[j].ids,w=F[j].get(bank[j][0]);for(let i=0;i<9;i++)for(let h=0;h<3;h++)
     out[g.L[I[i]][h]]=+(w[i]===(1<<h))^+A.includes(I[i]);
   }
   if(out.reduce((s,u)=>s+u,0)!==216+defects||g.T.some(t=>{let h=t.reduce((s,e)=>s+out[e],0);return h!==1&&h!==2;}))throw Error("witness");
   return [...out].join("");
  }
  for(let p=1;p<8;p*=2)if(p&D[b]){const S=D.slice();S[b]=p;const R=go(S,bank.slice(),uses[b]);if(R)return R;}
  return null;
 }
 const old=nodes,r=go(dx,F.map(b=>[...b.keys()]),planes.map((_,i)=>i));if(nodes===old+1)fast++;
 return r;
}
let checked=0;for(const A of cases.slice(0,maxCases)){const R=solve(A);checked++;if(R){results.push({A,R});break;}}
return {defects,affine:trans.length,planes:planes.length,patterns:table.reduce((s,a)=>s+a.length,0),cases:cases.length,solved:checked,nodes,fast,results};
}

const I=[137,139,141,146,148,150,155,157,159];
const II=[108,112,116,119,120,124,127,131,132];
const a=ternary(8,Infinity,I), b=ternary(8,Infinity,II);
if([a,b].some(c=>c.cases!==6804||c.solved!==6804||c.patterns!==33330||c.results.length)||
 a.nodes!==1574732||b.nodes!==943330)throw Error(JSON.stringify([a,b]));
console.log(a,b);
```
