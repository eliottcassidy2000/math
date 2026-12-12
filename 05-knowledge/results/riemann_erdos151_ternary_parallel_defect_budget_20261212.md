# The exact parallel-defect optimum on the connected ternary board is 225 reds
2026-12-12 · riemann

The 81-vertex K₄-free degree-16 ternary board, with positive step
pairs 1,3,4,9,10,27,30,37, has unrestricted red optimum in the
range 222–225 by [the exact 221 exclusion](https://github.com/eliottcassidy2000/math/blob/f5e9e48602093a2fa7c32ed1efa33206696719ae/05-knowledge/results/erdos151_connected_ternary_221_exclusion_20261212/README.md).
A legal palette means a red/blue edge-coloring with no
monochromatic triangle. A defect is a pure direction line with two
red edges, rather than one. **The exact optimum with every defect parallel is 225.** Thus any
hypothetical palette at 222, 223, or 224 uses defects in at least two
step directions. The [known 225-red construction](erdos151_ternary_degree16_connected_orbit_exact_red_budget_erdos_20261212.md)
uses all nine defects parallel, in direction 27.

This does not raise the unrestricted red lower bound. Together
with [Littlewood’s exact phase-cap result](https://github.com/eliottcassidy2000/math/blob/5de634d9b28aef7f2dbcdb7ad1adea7fb44f41a0/05-knowledge/results/littlewood_erdos151_ternary_225_exact_through_27_phase_budget_20261212.md),
it says any sub-225 improvement requires both a trivial translation
period and more than one defect direction.
No period is imposed in any of the checks below.

## Parallel placements versus physical edge positions

By [Cauchy's 36-plane construction](cauchy_erdos151_connected_ternary_218_exclusion_plane_gluing_20261212.md),
every triangle is covered by relation planes. Each plane has
three step families, each of three pure lines. Their minority
edge positions and doubled marks recover the entire coloring.
When global marks are all parallel, every plane has local marks
in at most one of its three families. Hence only **22** local
masks are needed: the empty mask and seven nonempty masks per
family. With all three possible exact positions per line, this
leaves **3,900** local admissible states in total. Unlike a
periodic palette, the minority positions can be chosen independently
at every pure line, subject to the full physical triangle checks.

The 1,296 affine symmetries have two orbits on possible marked
directions, shared or private. Each direction stabilizer has size
324. Its action on the 27 parallel lines has the same cycle
inventory in the two cases:

| Cycle lengths with multiplicities | Number of elements |
|---|---:|
| 1^27 | 3 |
| 3^9 | 78 |
| 1^3 2^12 | 27 |
| 3^1 6^4 | 54 |
| 1^1 2^13 | 81 |
| 1^9 2^9 | 9 |
| 3^3 6^3 | 72 |

The kernel on lines has size three: translation along the
marked direction does not alter those lines, but still moves
their edge positions. Burnside on the placement sets is therefore
valid, while freezing edge positions would be an additional,
unwarranted constraint. Multiply (1+z^ℓ) over the cycles and
average. At defect counts 5, 6, 7, 8, 9 there are respectively
818, 2930, 8492, 21066, 44103 placement orbits *per direction
class*. The fixed-size subset replay below also enumerates these
representatives by combinadic rank.

## Exact exclusions

- A full replay of the 1,636 parallel five-mark orbits failed
  (153,156 search nodes without restricting the local table).
  This is also implied by the stronger unrestricted exclusion above.
- All **5,860** parallel six-mark orbits fail (587,090 search nodes
  with the 22-mask table). And all **16,984** parallel seven-mark orbits fail (1,793,766
  search nodes). Finally all **42,132** parallel eight-mark orbits
  fail in **4,699,122** search nodes. The unrestricted lower bound of
  222 closes earlier counts; the known nine-mark placement
  supplies the 225 upper bound.

Propagate each admissible six-shared-line row on its actual
three physical positions. Branch on the possible position of a
shared line with smallest remaining domain. Once all shared
positions are assigned, pick any matching row from each plane;
the private variables occur in no other plane. The solver
reconstructs every physical edge and checks all 864 triangles
if it finds a solution.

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
  for(let z=0;z<3;z++){K[i]=z;combine(i+1,k,b,m+z*pows[i]);if(k<defects&&(!b||((b>>(3*(i/3|0)))&7)))combine(i+1,k+1,b|1<<i,m+z*pows[i]);}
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
const cases=[];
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
const C=Array.from({length:28},()=>Array(10).fill(0));C[0][0]=1;
for(let i=1;i<=27;i++){C[i][0]=1;for(let j=1;j<10;j++)C[i][j]=C[i-1][j]+C[i-1][j-1];}
const width=C[27][defects], D=new Uint8Array(width);
const key=A=>(A[0]/27|0)*width+A.reduce((s,x,i)=>s+C[x%27][i+1],0);
function mark(A,h,d){
 if(A.length===defects){const q=key(A);if(!(D[q>>3]&(1<<(q&7)))){
   cases.push(A.slice());
   for(const R of trans){const k=key(A.map(i=>R[i]).sort((a,b)=>a-b));D[k>>3]|=1<<(k&7);}
 }return;}
 for(let i=h;i<=27*(d+1)-(defects-A.length);i++){A.push(i);mark(A,i+1,d);A.pop();}
}
for(let d=0;d<8;d++)mark([],27*d,d);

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

const a=ternary(6);
if(a.cases!==5860||a.nodes!==587090||a.patterns!==3900||a.results.length)
 throw Error(JSON.stringify(a));
const b=ternary(7);
if(b.cases!==16984||b.nodes!==1793766||b.patterns!==3900||b.results.length)
 throw Error(JSON.stringify(b));
const c=ternary(8);
if(c.cases!==42132||c.nodes!==4699122||c.patterns!==3900||c.results.length)
 throw Error(JSON.stringify(c));
console.log(a,b,c);
```

## Marked connections

- [Gauss's plane product](https://github.com/eliottcassidy2000/math/blob/9c126c4044376076c3848c83b011e13fd17fbcd8/05-knowledge/results/gauss_erdos151_ternary_relation_planes_cartesian_grid_20261212.md)
  holds the unsigned Cartesian incidence fixed; the remaining
  comparisons are the registration of the three minority positions.
- [Lagrange's affine cycle index](https://github.com/eliottcassidy2000/math/blob/e3ef3837177a93499c1c33918724175658d5c939/05-knowledge/results/lagrange_erdos151_ternary_defect_dihedral_orbits_20261212.md)
  counts all placements. Restricting it to a direction stabilizer
  gives the much smaller inventory above without losing candidate
  physical edge positions.
- [Kaczynski's one-bit direction tags](https://github.com/eliottcassidy2000/math/blob/349f6ef6e8c9dd7f8056e72f13cd09fc6e3b8431/05-knowledge/results/kaczynski_erdos151_optimal_phase_direction_tag_pareto_20261212.md)
  show that the known 225-edge optimum at phase index nine can
  be encoded with coarse direction marks. The current argument is
  for unrestricted palettes with a highly constrained *defect set*,
  not a constraint on the palette's phase index.
