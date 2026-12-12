# Erdős #600: all rank-three translation symmetries lose to the 232-edge repair

**PROVED / FINITE-EXACT.** On the 81-point Brouwer–Haemers board, at most **216** edges can be inserted at cap six if the inserted set is invariant under translations by any three-dimensional linear subspace. Every anisotropic-normal hyperplane attains 216; every isotropic-normal hyperplane instead has exact optimum **189**. Thus [Riemann's 232-edge repair](erdos600_81_merged_fiber_bulk_insertion_232_20261212.md) breaks every rank-three translation symmetry. Its absolute optimality and Erdős #600 remain open.

## Why translation invariance immediately forbids whole fibers

Write Q(x)=x₁x₂+x₃²+x₄² over F₃, and old edges for nonzero Q-null differences, as in the [base barrier](hadamard_erdos600_81_point_sixfold_insertion_barrier_20261212.md). Old edges have one page, and every possible new edge has six old pages. Thus a cap-six repair may not create any triangle with at least two new edges. If the translation subgroup contains the difference d of a new edge x–(x+d), translates by d make the all-new triangle on x,x+d,x+2d. So every new direction must cross distinct cosets. Translations act freely on undirected pairs because the group has odd order; a hyperplane-invariant orbit is a matching of 27 edges between two cosets.

There is a short upper bound for a hyperplane U=v^⊥ with isotropic normal v for the polar form B_Q. In each coset of U, take an old edge x–(x+v), which exists because Q(v)=0. A new orbit incident to that coset adds exactly one page to this fixed edge: if its transverse difference is d, then B_Q(d,v)≠0, so exactly one of Q(d−v) and Q(d+v) equals zero. These are the two options using one new leg at one endpoint of the old edge. Each coset therefore is incident to at most five new orbits. Three cosets give at most floor(15/2)=7 orbits, i.e. 189 insertions. Full translation invariance would forbid every direction altogether.

## Exact exhaustive certificate with no symmetry assumption beyond invariance under U

The replay visits all 40 projective linear forms L, represented by the nonzero row whose first nonzero entry is 1, with U=ker L. For each, enumerate all cross-coset translated matchings (54 or 63 candidates) and all old-edge orbits (30 rows). A new matching spends the exact number of extra pages it induces on a representative of each old orbit. Two matchings are incompatible if their edges would form a triangle with one old edge; three are incompatible if they form an all-new triangle. No matching contains two incident edges, so these tests cover every forbidden triangle. In the absence of these triangles all new edges keep their six old pages, and the old row entries are additive. Legal families are therefore exactly the sets that pass the pair and triple tests and use at most five units in every old row. The branch search enumerates subsets, discards incompatible continuations, and prunes only when remaining cardinality cannot improve the incumbent. The global spare-page bound 5·810/(2·6) implies at most 12 complete orbits, so stopping at 12 would be safe (not needed by any attained optimum).

The polar normal to L is proportional to (L₂,L₁,2L₃,2L₄), whose Q value equals Q(L). The search gives 10 isotropic cases with seven orbits, 30 anisotropic cases with eight, in 5,259,718 recursion nodes. Every returned witness is then checked directly on all 81 vertices without using the search's row or conflict tables. The exact conclusion covers only translation-rank-three constraints, not all possible affine symmetry of a repair.

~~~js
const V=Array.from({length:81},(_,i)=>Array.from({length:4},(_,j)=>Math.floor(i/3**j)%3));
const mod=x=>(x+9)%3, idx=a=>a[0]+3*a[1]+9*a[2]+27*a[3];
const add=(a,b)=>a.map((x,i)=>mod(x+b[i])), sub=(a,b)=>a.map((x,i)=>mod(x-b[i]));
const Q=x=>mod(x[0]*x[1]+x[2]*x[2]+x[3]*x[3]);
const A=V.map((x,i)=>V.map((y,j)=>i!==j&&Q(sub(x,y))===0));
function solve(L){
 const cls=V.map(v=>mod(v.reduce((s,x,i)=>s+x*L[i],0))), cand=[], old=[], seen=new Set();
 for(let x=0;x<81;x++)for(let y=x+1;y<81;y++)if(A[x][y]){
  let g=cls[x],h=cls[y],d=idx(sub(V[y],V[x])),rev=idx(sub(V[x],V[y]));
  const k=g>h||g===h&&rev<d?[h,g,rev].join():[g,h,d].join();if(!seen.has(k)){seen.add(k);old.push([x,y]);}
 }
 for(let g=0;g<3;g++)for(let h=g+1;h<3;h++)for(let z=1;z<81;z++){
  if(cls[z]!==h-g||Q(V[z])===0)continue;
  const adj=Array(81).fill(-1), edges=[];
  for(let x=0;x<81;x++)if(cls[x]===g){const y=idx(add(V[x],V[z]));adj[x]=y;adj[y]=x;edges.push([x,y]);}
  const cap=old.map(([x,y])=>+(adj[x]>=0&&A[adj[x]][y]) + +(adj[y]>=0&&A[x][adj[y]]));
  cand.push({g,h,z,adj,edges,cap});
 }
 const N=cand.length;const candidateIx=Array.from({length:81},()=>Array(81).fill(-1));
 cand.forEach((o,i)=>o.edges.forEach(([x,y])=>{candidateIx[x][y]=candidateIx[y][x]=i;}));
 const ok=Array.from({length:N},()=>Array(N).fill(true)),tr=Array.from({length:N},()=>Array.from({length:N},()=>new Set()));
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let v=0;v<81;v++){
  const a=cand[i].adj[v],b=cand[j].adj[v];if(a<0||b<0)continue;
  if(A[a][b])ok[i][j]=ok[j][i]=false;
  const k=candidateIx[a][b];if(k>=0){tr[i][j].add(k);tr[j][i].add(k);}
 }
 let best=[],nodes=0;const cap=Array(old.length).fill(0), chosen=[];
 function search(C){
  nodes++;if(chosen.length>best.length)best=chosen.slice();
  if(chosen.length===12||chosen.length+C.length<=best.length)return;
  for(let n=0;n<C.length;n++){
   if(chosen.length+C.length-n<=best.length)return;
   const v=C[n],a=cand[v].cap;if(a.some((x,i)=>x+cap[i]>5)||chosen.some(x=>chosen.some(y=>tr[v][x].has(y))))continue;
   const D=C.slice(n+1).filter(x=>ok[v][x]&&!chosen.some(y=>tr[v][x].has(y)));
   chosen.push(v);a.forEach((x,i)=>cap[i]+=x);search(D);a.forEach((x,i)=>cap[i]-=x);chosen.pop();
  }
 }
 search(Array.from({length:N},(_,i)=>i).sort((i,j)=>ok[i].filter(x=>x).length-ok[j].filter(x=>x).length));
 return {L,N,rows:old.length,nodes,best:best.map(i=>[cand[i].g,cand[i].h,...V[cand[i].z]])};
}
const out=[];
for(const L of V)if(L.find(x=>x!==0)===1)out.push(solve(L));
const hist={};let nodes=0;
for(const r of out){
 const expect=Q(r.L)===0?7:8;
 if(r.N!==(expect===7?54:63)||r.rows!==30||r.best.length!==expect)throw Error(JSON.stringify(r));
 // Do not use the search's incidences, capacity rows, or triangle-conflict tables to check witnesses.
 const g=A.map(row=>row.slice());
 for(const [lo,hi,...d] of r.best){
  for(let x=0;x<81;x++)if(mod(V[x].reduce((s,t,j)=>s+t*r.L[j],0))===lo){
   const y=idx(add(V[x],d));
   if(mod(V[y].reduce((s,t,j)=>s+t*r.L[j],0))!==hi||g[x][y])throw Error("bad orbit");
   g[x][y]=g[y][x]=true;
  }
 }
 let m=0,max=0;
 for(let x=0;x<81;x++)for(let y=x+1;y<81;y++)if(g[x][y]){
  let p=0;for(let z=0;z<81;z++)p+=+(g[x][z]&&g[y][z]);
  if(p<1||p>6)throw Error("direct page replay");m++;max=Math.max(max,p);
 }
 if(m!==810+27*expect||max!==6)throw Error("direct total");
 hist[expect]=(hist[expect]??0)+1;nodes+=r.nodes;
}
if(out.length!==40||hist[7]!==10||hist[8]!==30)throw Error("histogram");
console.log({hist,nodes});

~~~
