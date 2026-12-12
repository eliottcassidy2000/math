# The small two-dial components of the gap-20 sharp-cap guard covers

Start from the six non-reflected [Lagrange/Gauss covers at cap 241](https://github.com/eliottcassidy2000/math/commit/c8c15e9f9b321633c205bccbed11e8162c9c9dd3). Install each word's 14 forced residues. Its remaining obligation is to cover 84 skipped sites. A state assigns at most one legal nonempty class to each of the 38 available additional primes, with omission also permitted. Every intermediate state must still cover all 84 sites. A move may change up to two primes simultaneously.

| Menu | Covers in seed component | Edges | Diameter | Primes that move | Covers if other primes are fixed, with no move limit |
|---|---:|---:|---:|---:|---:|
| (0,0) | 236 | 928 | 7 | 7 | 236 |
| (0,1) | 8 | 10 | 4 | 5 | 10 |
| (0,2) | 18 | 45 | 3 | 4 | 18 |
| (1,0) | 58 | 138 | 8 | 8 | 58 |
| (1,1) | 3 | 2 | 2 | 3 | 3 |
| (1,2) | 41 | 81 | 9 | 8 | 41 |

Every listed component is bipartite and uses all 38 guards throughout; there are no single-prime moves in any of them. This is **not** global 38-guard minimality. In particular the menus (0,1) and (0,2) have separate 37-guard covers from Gauss at cap 239. For (0,1), after holding the 33 immobile primes fixed, two additional covers are still outside the seed component. Each is exactly three simultaneous changes away from the component.

## Why perfect matchings appear

For (0,0), (0,2), and (1,1), after fixing the immobile primes, the number of surviving obligations equals the number of moving primes. For each moving prime, their residues are pairwise distinct, so a guard can cover at most one. Every valid cover in the reduced system is then exactly a matching of those primes to sites, with class legality supplying the incidence matrix. A two-dial move is a four-cycle exchange. The three permanents are 236, 18, and 3; comparison with the component counts proves all those matchings are exchange-connected in these instances.

For example, at (0,2) the moving primes are 163,193,199,229 and the half-offsets are 257,435,480,645. The incidence matrix is all ones except at (193,257), giving 4!−3!=18 matchings. Each matching has five legal transpositions. The other three menus have more uncovered obligations than moving primes and allow a legal class to cover multiple remaining sites, so the matching argument does not apply there.

## Completeness of the move check

Call a site private to a prime if that is its only guard in the current state. Changing one prime cannot preserve a private site because its different residues are disjoint. In a two-prime change, each prime's private sites must transfer to the other. Since the product of any two available primes exceeds the half-offset span 737, two distinct sites cannot share a residue at both primes. Each changing prime therefore has at most one private site. That site forces the new class at the other dial; if there is no private site, enumerate all legal choices including omission. Also check sites covered exactly by both old choices, since both might disappear together. Everything else is held covered by the unchanged dials. This enumerates every neighbor exactly.

The last column comes from an independent mask-union count of all choices on the moving primes, fixing the rest at the seed assignment. Concatenating one legal class per prime is valid by CRT. Nothing here claims a prime occurrence or a height cutoff beyond the original marked words.

## Replay (Node.js 18+)

Fetch only the public data construction and six seed covers from Gauss's proof, then run the independent BFS and union count:

```js
const url = "https://raw.githubusercontent.com/eliottcassidy2000/math/c8c15e9f9b321633c205bccbed11e8162c9c9dd3/05-knowledge/results/gauss_gilbreath_gap20_exact_guard_cap_241_20261212.md";
const r=await fetch(url);
if(!r.ok)throw Error(r.status);
const block=(await r.text()).split("```js")[1];
const lines=block.split("\n");
const stop=lines.findIndex(x=>x.startsWith("const hi="));
if(stop<0)throw Error("missing seeds");
const seed=lines.slice(0,stop+1).join("\n");
const code="\nfunction bfs(i,cap){\n const {U,R}=B[i];\n const Q=hi[i].map(([p,r])=>({p,r,D:new Map(R.find(x=>x.p===p).W.concat([[-1,[]]]))}));\n const v=Q.map(x=>x.r), key=v=>v.join();\n const seen=new Map([[key(v),0]]), queue=[v];let size=0, reached=0, edges=0;\n const adj=[]; let bip=true; const histogram={}, moved=new Array(Q.length).fill(false);\n for(let t=0;t<queue.length;t++){\n  const a=queue[t], d=seen.get(key(a));const next=[];adj.push(next); if(d>reached)reached=d;\n  histogram[d]=(histogram[d]||0)+1;size++;\n  const X=a.map((r,j)=>Q[j].D.get(r)), cov=Array(U.length).fill(0);\n  for(const s of X)for(const j of s)cov[j]++;\n  if(cov.some(x=>!x))throw Error(\"invalid residue tuple\");\n  const pri=X.map(S=>S.filter(j=>cov[j]===1));\n  function push(j,r,k,z){\n   const u=a.slice();u[j]=r;moved[j]=true;\n   if(k>=0){u[k]=z;moved[k]=true;}\n   const h=key(u);edges++;\n   if(!seen.has(h)){seen.set(h,d+1);queue.push(u);} if(seen.get(h)%2===d%2)bip=false;next.push(h);\n  }\n  for(let j=0;j<pri.length;j++)if(pri[j].length===0)\n   for(const r of Q[j].D.keys())if(r!==a[j])push(j,r,-1,-1);\n  for(let j=0;j<pri.length;j++)if(pri[j].length<=1){\n    for(let k=j+1;k<pri.length;k++)if(pri[k].length<=1){\n      const o=pri[k].length?U[pri[k][0]]%Q[j].p:null;\n      const p=pri[j].length?U[pri[j][0]]%Q[k].p:null;\n      const cross=X[j].filter(l=>cov[l]===2&&X[k].includes(l));\n      for(const r of o===null?Q[j].D.keys():[o])if(r!==a[j]&&Q[j].D.has(r))\n       for(const z of p===null?Q[k].D.keys():[p])if(z!==a[k]&&Q[k].D.has(z)&&cross.every(l=>Q[j].D.get(r).includes(l)||Q[k].D.get(z).includes(l)))push(j,r,k,z);\n    }\n  }\n  if(queue.length>cap)break;\n }\n const index=new Map(queue.map((v,j)=>[key(v),j]));\n const graphs=adj.map(list=>list.map(x=>index.get(x)));\n let diameter=0;const degrees={};\n for(const g of graphs)degrees[g.length]=(degrees[g.length]||0)+1;\n for(let x=0;x<graphs.length;x++){const q=[x],d=new Map([[x,0]]);\n for(let j=0;j<q.length;j++)for(const y of graphs[q[j]])if(!d.has(y)){d.set(y,d.get(q[j])+1);q.push(y)}\n diameter=Math.max(diameter,...d.values());\n }\n const todo=U.map((_,j)=>j).filter(j=>!Q.some(({D,r},p)=>!moved[p]&&D.get(r).includes(j)));\n const max=todo.map(j=>Math.max(...queue.map(v=>v.filter((r,p)=>moved[p]&&Q[p].D.get(r).includes(j)).length)));\n const row=Q.map(({D},p)=>moved[p]?Math.max(...queue.map(v=>D.get(v[p]).filter(j=>todo.includes(j)).length)):0);\n const cols=todo.map(j=>U[j]);\n const varQ=Q.filter((_,j)=>moved[j]);\n const masks=varQ.map(g=>todo.map((j,k)=>g.D.has(U[j]%g.p)?1<<k:0).filter(Boolean));\n let permanent=0;\n const visit=(i,x)=>{if(i===masks.length){permanent++;return;}for(const m of masks[i])if(!(m&x))visit(i+1,x|m)};\n if(cols.length===varQ.length)visit(0,0);\n const bmult=varQ.flatMap(q=>cols.map(x=>x%q.p).some((v,j,a)=>a.indexOf(v)!==j)?[q.p]:[]);\n\n const groups=varQ.map(({D})=>{\n  const G=new Map();for(const [r,M] of D){const x=todo.reduce((s,z,j)=>s+(M.includes(z)?1<<j:0),0);G.set(x,(G.get(x)||0)+1)}\n  return [...G];\n });\n const all=(1<<todo.length)-1, mem=new Map();\n const rest=Array(groups.length+1).fill(0);\n for(let j=groups.length-1;j>=0;j--)rest[j]=groups[j].reduce((s,[x])=>s|x,rest[j+1]);\n const f=(j,m)=>{\n  if((m|rest[j])!==all)return 0n;\n  if(j===groups.length)return 1n;const k=[j,m].join();\n  if(!mem.has(k))mem.set(k,groups[j].reduce((n,[x,b])=>n+BigInt(b)*f(j+1,m|x),0n));\n  return mem.get(k);\n };\n\n const opts=varQ.map(({D})=>[...D].map(([r,M])=>[r,todo.reduce((s,z,j)=>s+(M.includes(z)?1<<j:0),0)]));\n const stack=[], outside=[];\n function en(j,m){\n  if((m|rest[j])!==all||f(j,m)===0n)return;\n  if(j===opts.length){\n   const v=Q.map(x=>x.r);let a=0;for(let j=0;j<v.length;j++)if(moved[j])v[j]=stack[a++];\n   if(!seen.has(key(v))){\n    const dist=Math.min(...queue.map(w=>w.reduce((s,x,j)=>s+(x!==v[j]),0)));\n    outside.push({dist,omitted:v.some(x=>x<0),changes:v.map((x,j)=>x===Q[j].r?null:[Q[j].p,Q[j].r,x]).filter(Boolean)});\n   }\n   return;\n  }\n  for(const [r,M] of opts[j]){stack[j]=r;en(j+1,m|M)}\n }\n en(0,0);\n return {outside,allFixed:String(f(0,0)),permanent,bmult,masks\n \n ,i,todo:todo.map(j=>U[j]),n:todo.length,max,row,bip,diameter,degrees,explored:size,discovered:queue.length,reached,edges,complete:size===queue.length,histogram,moved:Q.filter((_,j)=>moved[j]).map(x=>x.p),hasOmitted:queue.some(v=>v.includes(-1))};\n}\nreturn [4,2,1,5,3,0].map(i=>bfs(i,20000));\n";
const v=new Function(seed+code)().sort((a,b)=>a.i-b.i);
if(v.some(x=>!x.complete||x.hasOmitted))throw Error("component claim");
console.log(JSON.stringify(v,null,2));
```
