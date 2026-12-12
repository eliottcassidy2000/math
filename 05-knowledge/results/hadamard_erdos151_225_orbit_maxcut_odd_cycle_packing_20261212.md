# Exact distance to bipartite for the two periodic 225-red palette orbits
2026-12-12 · hadamard

The 144 two-tag 225-red optima have maximum red cut **186**, so 39 red-edge deletions are necessary and sufficient to make their red graph bipartite. The 72 three-tag optima have maximum red cut **183**, so their deletion distance is **42**. This uses the [two affine orbits](https://github.com/eliottcassidy2000/math/blob/5c81502fc727ac4a882790cb8956149dfad0ad59/05-knowledge/results/euler_erdos151_optimal_225_palette_cycles_and_phase_hamming_geometry_20261212.md) and checks one representative of each. It concerns the red graphs alone, not a bipartite selector that retains triangle coverage, and not maximum cut in the full 648-edge ambient graph.

## A saturated odd-cycle packing, then an integer slack test

A cut has an odd number of uncut edges on every odd cycle. Assign rational weights to finitely many 5- and 7-cycles, and translate them through the nine-element palette kernel. The resulting weighted cycles give each of the 225 physical red edges total weight exactly 1. If every odd cycle contributed only one uncut edge, the weighted cost would be 37.8 in the two-tag case and 40.2 in the three-tag case. Thus the raw packing lower bounds are 38 and 41. To rule out those last values, keep the odd parity rather than its mere lower bound: in a partially assigned cut, r known uncut edges on a cycle force at least r|1 uncut edges. If an undecided edge were uncut on an odd-r cycle, this lower bound would increase by two. Propagate the consequently forced cut edges and branch over a still-unnamed vertex. The weighted contradiction closes at 59 and 1,447 search nodes respectively, without reaching a full assignment. The two displayed upper cuts attain 39 and 42.

The comparison exposes information that neither the budget 225 nor the affine orbit sizes alone express: the two marked red graphs have different distances to losing their odd-cycle structure. Exploratory floating-point optimization found the cycle packets, but all coefficient, saturation, and branching checks below are exact integer arithmetic.

## Standalone replay

Cycle entries are undirected endpoint pairs. Integer cycle weights are divided by 30 or 240, respectively. The replay checks each packet consists of simple odd cycles and each edge's total load before using any weight.

```js

const data=[{"phase":1,"k":30,"red":39,"R":["000001011","010001001","101100000","000100011","110000100","110001001","000110100","001010001"],"C":[[4,[[2,5],[76,5],[76,22],[19,22],[19,2] ]],
[6,[[0,10],[10,11],[65,11],[65,74],[74,0] ]],
[7,[[2,0],[56,2],[56,59],[32,59],[31,32],[4,31],[0,4] ]],
[15,[[1,31],[27,31],[27,36],[38,36],[1,38] ]],
[1,[[2,0],[56,2],[56,59],[59,68],[68,75],[74,75],[74,0] ]],
[12,[[18,1],[24,18],[24,34],[34,55],[55,1] ]],
[1,[[0,4],[75,4],[75,24],[17,24],[17,11],[10,11],[0,10] ]],
[7,[[0,4],[4,5],[23,5],[77,23],[77,57],[27,57],[0,27] ]],
[1,[[0,4],[4,5],[5,12],[66,12],[57,66],[27,57],[0,27] ]],
[4,[[0,4],[4,7],[61,7],[60,61],[33,60],[33,27],[0,27] ]],
[1,[[0,4],[4,7],[7,16],[16,37],[37,47],[47,74],[74,0] ]],
[7,[[18,1],[24,18],[24,34],[31,34],[1,31] ]],
[2,[[2,0],[2,11],[17,11],[68,17],[68,75],[75,4],[0,4] ]],
[7,[[6,1],[24,6],[24,34],[34,55],[55,1] ]],
[10,[[6,1],[8,6],[8,17],[17,11],[65,11],[55,65],[55,1] ]],
[4,[[2,0],[56,2],[56,59],[59,68],[68,75],[75,4],[0,4] ]],
[1,[[0,4],[75,4],[68,75],[68,17],[17,11],[10,11],[0,10] ]],
[5,[[2,0],[62,2],[58,62],[55,58],[73,55],[73,74],[74,0] ]],
[15,[[0,10],[70,10],[70,65],[65,74],[74,0] ]],
[2,[[0,4],[4,7],[7,16],[16,26],[26,47],[47,74],[74,0] ]],
[7,[[6,1],[60,6],[80,60],[71,80],[41,71],[38,41],[1,38] ]],
[7,[[19,2],[19,22],[21,22],[21,3],[54,3],[56,54],[56,2]] ]],"w":"011010100110100111000111010110101011000011010011110100100011010011110000010100111"},
{"phase":2,"k":240,"red":42,"R":["101000001","100001001","000110100","110000001","100010110","100000011","010110000","011001000"],"C":[[90,[[0,1],[19,1],[19,29],[8,29],[8,0] ]],
[90,[[0,9],[56,9],[29,56],[29,27],[0,27] ]],
[60,[[2,5],[4,5],[4,13],[13,16],[15,16],[62,15],[62,2] ]],
[51,[[0,9],[9,13],[13,16],[70,16],[33,70],[33,27],[0,27] ]],
[12,[[4,7],[6,7],[60,6],[60,54],[56,54],[29,56],[29,32],[31,32],[4,31] ]],
[54,[[0,1],[1,28],[28,65],[65,74],[74,0] ]],
[33,[[0,3],[3,33],[32,33],[50,32],[50,53],[53,74],[74,0] ]],
[30,[[8,0],[8,15],[15,42],[41,42],[14,41],[10,14],[0,10] ]],
[54,[[0,9],[11,9],[65,11],[65,74],[74,0] ]],
[60,[[1,11],[16,11],[16,37],[28,37],[1,28] ]],
[90,[[19,1],[19,49],[45,49],[45,28],[1,28] ]],
[12,[[8,0],[8,29],[19,29],[9,19],[0,9] ]],
[24,[[0,1],[1,28],[34,28],[30,34],[30,40],[10,40],[0,10] ]],
[18,[[8,0],[8,29],[46,29],[46,76],[76,79],[79,74],[74,0] ]],
[30,[[0,1],[1,11],[65,11],[65,74],[74,0] ]],
[30,[[0,1],[61,1],[60,61],[30,60],[30,40],[10,40],[0,10] ]],
[150,[[1,11],[11,9],[56,9],[61,56],[61,1] ]],
[24,[[7,2],[4,7],[4,13],[9,13],[15,9],[62,15],[62,2] ]],
[138,[[0,3],[23,3],[20,23],[10,20],[0,10] ]],
[18,[[8,0],[8,29],[29,38],[38,41],[14,41],[10,14],[0,10] ]],
[4,[[0,1],[1,28],[34,28],[34,35],[35,62],[59,62],[59,57],[57,3],[0,3]] ]],"w":"010111011100001010011010101100001010011110100110100111001110101111101001100001010"}];
function check({phase,k,red,R,C,w}){
 const n=81,S=[1,3,4,9,10,27,30,37],D=[1,3,9,27],A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>D.reduce((s,k)=>s+k*((Math.floor(i/k)+Math.floor(j/k))%3),0)));
 const coord=i=>{const[x,y,z,t]=D.map(k=>Math.floor(i/k)%3);return [(x+y)%3,(phase*(x+z)+t)%3];};
 const G=A.flatMap((_,i)=>coord(i).every(x=>x===0)?[i]:[]);
 const edges=[],N=A.map(()=>[]),Ed=A.map(()=>A.map(()=>-1));
 for(let i=0;i<n;i++){const [a,b]=coord(i);
  for(let j=0;j<8;j++)if(R[j][a+3*b]==="1"){const u=A[i][S[j]];Ed[i][u]=Ed[u][i]=edges.length;edges.push([i,u]);N[i].push(u);N[u].push(i);}
 }
 const loads=edges.map(()=>0),Q=[];
 let total=0;
 for(const [weight,E] of C){
  const v=new Set(E.flat()), reach=new Set([E[0][0]]);
  if(E.length<3||E.length%2===0||v.size!==E.length)throw Error("cycle length");
  for(const i of v)if(E.filter(e=>e.includes(i)).length!==2)throw Error("cycle degree");
  for(let r=0;r<E.length;r++)for(const [i,j] of E)if(reach.has(i)||reach.has(j)){reach.add(i);reach.add(j);}
  if(reach.size!==E.length)throw Error("cycle connectivity");
  for(const t of G){const es=E.map(([i,j])=>Ed[A[i][t]][A[j][t]]);
   if(es.includes(-1))throw Error("cycle edge absent");
   for(const e of es)loads[e]+=weight;
   Q.push([weight,es.map(e=>edges[e])]);total+=weight;
  }
 }
 if(G.length!==9||edges.length!==225||loads.some(v=>v!==k)||total!==(phase===1?1134:9648))throw Error("packing");
 const cost=x=>edges.reduce((s,[i,j])=>s+(x[i]===x[j]),0);
 if(w.length!==81||cost(w)!==red)throw Error("cut");
 const budget=(red-1)*k;
 let nodes=0,leaves=0;
 function scan(x){
  nodes++;
  let change=true;
  while(change){
   change=false;let lower=0;const rows=[];
   for(const [w,es] of Q){let r=0,F=[];
    for(const [a,b] of es)if(x[a]<0||x[b]<0)F.push([a,b]);else if(x[a]===x[b])r++;
    lower+=w*(r|1);rows.push([w,r,F]);
   }
   if(lower>budget)return false;
   for(const [w,r,F] of rows)if((r&1)&&lower+2*w>budget)for(const [a,b] of F){
    if(x[a]>=0&&x[b]<0){x[b]=1-x[a];change=true;}
    if(x[b]>=0&&x[a]<0){x[a]=1-x[b];change=true;}
   }
  }
  let i=-1,m=-1;
  for(let j=0;j<n;j++)if(x[j]<0){const s=N[j].reduce((v,u)=>v+(x[u]<0?1:10),0);if(s>m){m=s;i=j;}}
  if(i===-1){leaves++;return cost(x)<red;}
  const y=x.slice();y[i]=0;if(scan(y))return true;x[i]=1;return scan(x);
 }
 const V=Array(n).fill(-1);V[0]=0;if(scan(V))throw Error("counterexample");
 return {phase,red,cut:225-red,nodes,leaves,total,scale:k};
}
const result=data.map(check);

if(result.map(r=>r.nodes).join()!=="59,1447" || result.some(r=>r.leaves))
 throw Error(JSON.stringify(result));
console.log(result);
```

## All maximum cuts, with the cut sides unlabelled

Enumerating at the exact attained budget, rather than a budget one below it, gives **393** max cuts for the two-tag representative and **6** for the three-tag representative. This counts cuts on the labelled graph modulo a global exchange of the two sides (vertex 0 is pinned), not modulo translations. Split by smaller side and by the size of the cut's full translation stabilizer:

| Orbit | Smaller side | Stabilizer size | Number |
| --- | ---: | ---: | ---: |
| Two tags | 40 | 1 | 243 |
| Two tags | 39 | 1 | 135 |
| Two tags | 39 | 3 | 15 |
| Three tags | 39 | 3 | 6 |

In particular, the two-tag graph can have an aperiodic maximum cut, while the three-tag graph cannot. The stabilizer counted here is the ordinary equality stabilizer of the raw side word in F₃⁴. A translation cannot exchange the sides on 81 vertices, since the sizes differ.

To replay the census using the same code, set `budget=red*k`, initialize `const claims=[]`, and replace the completed-assignment branch by `if(i===-1){leaves++;if(cost(x)===red)claims.push(x.join(""));return false;}`. After the scan, for each saved word set `side=Math.min(word.replaceAll("0","").length,word.replaceAll("1","").length)` and `stab=A.filter((_,t)=>[...word].every((b,i)=>b===word[A[i][t]])).length`. The scan visits 12,991 and 17,111 nodes respectively. The smaller-budget checks above stay unchanged in the primary replay.
