# Which 27-phase quotients admit a triangle-free untagged target?

Of the 32 noncollapsing one-dimensional translation kernels of the connected 81-vertex ternary board, **exactly eight** admit a triangle-free target on the resulting 27 vertex labels. They form two affine orbits, with kernel generators 7 and 21 in least-significant-digit ternary. Both admit a **234 physical red-edge witness**, improving the previous 270-edge witness at this representation. This is an upper bound, **not** the optimal 27-phase red-edge cost. By [Littlewood's separate phase-budget result](https://github.com/eliottcassidy2000/math/blob/5de634d9b28aef7f2dbcdb7ad1adea7fb44f41a0/05-knowledge/results/littlewood_erdos151_ternary_225_exact_through_27_phase_budget_20261212.md), the minimum under this stricter rule lies in [225,234]. The physical unrestricted interval is 222–225.

This extends [Shannon's 27-phase existence and minimal-index proof](https://github.com/eliottcassidy2000/math/blob/c4af9c5e972392734a48aed4699fb6f7ffc74f09/05-knowledge/results/shannon_erdos151_triangle_free_vertex_quotient_exact_27_phases_20261212.md) and preserves [Euler's distinction between liftable and ghost triangles](https://github.com/eliottcassidy2000/math/blob/cb5c9350de1c0cce465d7a3522decfc51df0f5c1/05-knowledge/results/euler_erdos151_nine_vertex_ghost_phase_universal_pareto_20261212.md).

## Exact kernel census

Fix a kernel. Any phase pair that no physical edge projects onto may be taken blue: turning it blue cannot leave an original triangle unhit or create a red triangle. On the remaining pairs, each distinct projected original triangle contributes a positive clause, and every triangle of the phase support graph contributes a clause forbidding all three pairs red. A support triangle outside the positive list is a ghost, but is still required not to be all-red. All noncollapsing kernels are covered by the verified 16 signed linear symmetries. Translations act trivially on the kernel itself.

| Generator | Orbit size | Support edges | Lifted triangles | Ghost triangles | Feasible |
| --- | ---: | ---: | ---: | ---: | --- |
| 7 | 4 | 162 | 216 | 54 | yes |
| 12 | 8 | 189 | 279 | 162 | no |
| 13 | 4 | 162 | 216 | 108 | no |
| 21 | 4 | 162 | 216 | 54 | yes |
| 22 | 4 | 189 | 279 | 162 | no |
| 39 | 4 | 189 | 279 | 162 | no |
| 49 | 4 | 216 | 288 | 324 | no |

The compatibility check does not impose a restrictive budget. Every support edge belongs to exactly one projected pure line. Its weight is the number of selected physical directions above its projected direction. The weights of one edge from each line sum to 72; no legal line can have three reds, so total excess is at most 72. The replay uses a cap of 144 on excess for feasibility. The five infeasible representatives exhaust their search in 227, 189, 255, 541 and 609 nodes respectively.

## Why the two yes rows look identical, and what is still different

The two feasible quotients have linearly isomorphic unweighted positive-triangle systems. In labels ordered by least base-three representative, generator 7 has six directions 1,3,4,9,10,13 with mixed triples (1,3,4), (1,9,10), (3,10,13), (4,9,13); the third listed triple does not lift. Generator 21 has directions 1,3,4,9,12,13 with triples (1,3,4), (1,12,13), (3,9,12), (4,9,13); the second does not lift. These are the four faces of a six-direction tetrahedral arrangement, with one face distinguished. There are three affine plane cosets of each face, and their incidence by shared pure lines is K3,3,3,3, since two distinct rank-two subspaces span the rank-three quotient and every pair of their cosets meets in a line.

A linear isomorphism may keep the entire lifted-vs-ghost distinction and still change the physical edge weights: in direction order the weights are (3,1,1,1,1,1) and (1,2,2,1,1,1). The two triples of positive planes match up to relabeling, but weight multiplicities cannot match. The two displayed 60-edge target palettes each double six lines of one weight-one direction and lift to 234 reds. Direct checking on the 81 vertices gives 774 original triangles with one red and 90 with two. Checking all triples of distinct labels gives zero target red triangles.

## Replay

Each target witness stores one minority-edge trit per pure line and a list of the six doubled line indices. A trit names the blue edge on a doubled line, red otherwise.

```js

const S=[1,3,4,9,10,27,30,37], V=Array.from({length:81},(_,i)=>[1,3,9,27].map(p=>Math.floor(i/p)%3)), enc=v=>v.reduce((s,x,i)=>s+x*3**i,0), add=(x,y)=>enc(V[x].map((z,i)=>(z+V[y][i])%3)), neg=x=>add(x,x), norm=x=>V[x].find(Boolean)===2?neg(x):x;
const A=new Set(S.flatMap(s=>[s,neg(s)])), link=(x,y)=>A.has(add(y,neg(x))), T=[];
for(let x=0;x<81;x++)for(let y=x+1;y<81;y++)if(link(x,y))for(let z=y+1;z<81;z++)if(link(x,z)&&link(y,z))T.push([x,y,z]);
const P=V.map((v,i)=>i).filter(x=>x===norm(x)&&x&&!S.includes(x));
const G=[[1,3,9,27],[1,20,8,54],[2,6,18,54],[2,10,4,27],[3,1,60,20],[3,27,8,10],[6,2,30,10],[6,54,4,20],[10,2,74,6],[10,27,18,3],[20,1,37,3],[20,54,9,6],[27,3,74,1],[27,10,60,2],[54,6,37,2],[54,20,30,1]].map(B=>V.map(v=>v.reduce((s,z,i)=>add(s,z===0?0:z===1?B[i]:neg(B[i])),0)));
const used=new Set(), K=[];
for(const x of P)if(!used.has(x)){const imgs=new Set(G.map(g=>norm(g[x])));for(const z of imgs)used.add(z);K.push([x,imgs.size]);}
function model(k){
 const can=x=>Math.min(x,add(x,k),add(x,neg(k))), labels=[...new Set(V.map((_,x)=>can(x)))].sort((x,y)=>x-y), quotient=V.map((_,x)=>labels.indexOf(can(x)));
 const I=(a,b)=>Math.min(a,b)*27+Math.max(a,b), pairs=[], weight=[], A=new Int16Array(729).fill(-1), lines=[], lineOf=[];
 for(let a=0;a<27;a++)for(let b=a+1;b<27;b++){
  const Q=add(labels[b],neg(labels[a])), hit=S.filter(s=>can(s)===can(Q)||can(neg(s))===can(Q));
  if(!hit.length)continue;A[I(a,b)]=pairs.length;pairs.push([a,b]);weight.push(hit.length);
 }
 for(let e=0;e<pairs.length;e++)if(lineOf[e]===undefined){
  const [a,b]=pairs[e], c=quotient[neg(add(labels[a],labels[b]))], W=[e,A[I(a,c)],A[I(b,c)]];
  if(W.some(q=>q<0||lineOf[q]!==undefined||weight[q]!==weight[e]))throw Error("pure quotient");
  W.forEach(q=>lineOf[q]=lines.length);lines.push(W);
 }
 const lifts=new Set(T.map(t=>t.map(x=>quotient[x]).sort((a,b)=>a-b).join()));
 const clauses=[], inc=Array.from(pairs,()=>[]);let negs=0;
 for(let a=0;a<27;a++)for(let b=a+1;b<27;b++)if(A[I(a,b)]>=0)for(let c=b+1;c<27;c++)if(A[I(a,c)]>=0&&A[I(b,c)]>=0){
  const xs=[A[I(a,b)],A[I(a,c)],A[I(b,c)]], pp=lifts.has([a,b,c].join());
  for(const e of xs)inc[e].push(clauses.length);clauses.push({xs,pp});
  if(!pp)negs++;
 }
 if(lines.reduce((s,L)=>s+weight[L[0]],0)!==72)throw Error("base cost");
 return {k,labels,quotient,pairs,weight,lines,lineOf,clauses,inc,lifts:lifts.size,negs};
}

function solve(m,cap,limit){
 const {pairs,weight,lines,lineOf,clauses,inc}=m, E=pairs.length, C=clauses.length, S=new Int8Array(E), r=new Uint8Array(C), b=new Uint8Array(C), lred=new Uint8Array(lines.length);
 const q=new Int16Array(C*6), trail=[], pos=clauses.flatMap((t,i)=>t.pp?[i]:[]), seen=new Int32Array(E);let qn=0, cost=0,nodes=0,skip=false,found=null,stamp=0;
 function set(e,v){
  if(S[e])return S[e]===v;
  S[e]=v;trail.push(e);let ok=true;
  if(v===1&&lred[lineOf[e]]++>0){cost+=weight[e];if(cost>cap)ok=false;}
  for(const j of inc[e]){
   if(v===1){if(++r[j]===3)ok=false;else if(r[j]===2)q[qn++]=j+1;}
   else if(++b[j]===3&&clauses[j].pp)ok=false;else if(b[j]===2&&clauses[j].pp)q[qn++]=-j-1;
  }
  return ok;
 }
 function back(n){
  while(trail.length>n){
   const e=trail.pop(),v=S[e];
   if(v===1&&lred[lineOf[e]]-->1)cost-=weight[e];
   for(const j of inc[e])if(v===1)r[j]--;else b[j]--;
   S[e]=0;
  }
  qn=0;
 }
 function dfs(){
  if(++nodes>limit){skip=true;return false;}
  let h=0,vc=-1;
  for(;;){
   while(h<qn){
    const j0=q[h++],j=Math.abs(j0)-1,v=j0>0?-1:1;
    if(v===1&&r[j]||v===-1&&b[j])continue;
    for(const e of clauses[j].xs)if(!S[e]&&!set(e,v))return false;
   }
   if(cap-cost===vc)break;vc=cap-cost;
   let tagged=false;
   for(let l=0;l<lines.length;l++)if(lred[l]&&weight[lines[l][0]]>vc)for(const e of lines[l])if(!S[e]){tagged=true;if(!set(e,-1))return false;}
   if(!tagged)break;
  }
  qn=0;let chosen=-1,best=-1,delta=0;stamp++;
  for(const j of pos)if(!r[j]){
   const X=clauses[j].xs;
   let n=0, hit=0,paid=0,deg=0;
   for(const e of X)if(!S[e]){n++;deg+=inc[e].length;if(seen[e]===stamp)hit++;if(lred[lineOf[e]])paid++;}
   if(!n)throw Error("unit");
   if(paid===n&&!hit){
    delta+=Math.min(...X.flatMap(e=>!S[e]?[weight[e]]:[]));
    if(delta+cost>cap)return false;
    for(const e of X)if(!S[e])seen[e]=stamp;
   }
   const z=100*(3-n)+20*paid+deg;
   if(z>best){best=z;chosen=j;}
  }
  if(chosen<0){found=Array.from(S).flatMap((x,i)=>x===1?[i]:[]);return true;}
  let e=-1,s=-Infinity;
  for(const x of clauses[chosen].xs)if(!S[x]){
   const score=(lred[lineOf[x]]?-40:0)+inc[x].reduce((a,j)=>a+(clauses[j].pp&&!r[j]?1:0),0);
   if(score>s){s=score;e=x;}
  }
  const p=trail.length;
  if(set(e,1)&&dfs())return true;
  back(p);if(skip)return false;
  if(set(e,-1)&&dfs())return true;
  back(p);return false;
 }
 dfs();return {nodes,skip,found};
}

const F=[];
for(const [k,orbit] of K){
 const m=model(k),r=solve(m,144,1000000);
 if(r.skip)throw Error("limit");
 F.push([k,orbit,r.found!==null,r.nodes,m.pairs.length,m.lifts,m.negs]);
}
if(JSON.stringify(F)!==JSON.stringify([[7,4,true,62,162,216,54],[12,8,false,227,189,279,162],[13,4,false,189,162,216,108],[21,4,true,66,162,216,54],[22,4,false,255,189,279,162],[39,4,false,541,189,279,162],[49,4,false,609,216,288,324]]))throw Error("kernel census");
function verify({k,R,D}){
 const m=model(k), tag=new Set(D), red=new Set();
 for(const [i,L] of m.lines.entries())for(const [j,e] of L.entries())if((+R[i]===j)!==tag.has(i))red.add(m.pairs[e].join());
 const edge=(a,b)=>red.has([a,b].sort((x,y)=>x-y).join());
 let reds=0, hist=[0,0,0,0];
 for(let x=0;x<81;x++)for(let y=x+1;y<81;y++)if(link(x,y)&&edge(m.quotient[x],m.quotient[y]))reds++;
 for(const [x,y,z] of T)hist[+edge(m.quotient[x],m.quotient[y])+ +edge(m.quotient[x],m.quotient[z])+ +edge(m.quotient[y],m.quotient[z])]++;
 for(let a=0;a<27;a++)for(let b=a+1;b<27;b++)for(let c=b+1;c<27;c++)if(edge(a,b)&&edge(a,c)&&edge(b,c))throw Error("ghost");
 if(reds!==234||hist.join()!=="0,774,90,0"||red.size!==60)throw Error("witness");
 return {k,reds,hist};
}
console.log(F,[{"k":7,"R":"001222220011021022100122110021200101110201210110122022","D":[3,8,17,24,31,35],"reds":234,"hist":[0,774,90,0]},{"k":21,"R":"001222222101020120010120200201211101110122022110201210","D":[3,8,17,23,32,35],"reds":234,"hist":[0,774,90,0]}].map(verify));

```
