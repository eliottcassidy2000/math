# Square-sum readings through 42: exact anchor tradeoff at distances four and five

Extend [Euler's one-error signless read budgets](https://github.com/eliottcassidy2000/math/blob/c5d746fabc154b7769783a0198d2078fdeb68302/research/square-sum-first-42-signless-edge-fault-budgets.md). A physical edge ij is available when i+j is a square; its read reports x_i+x_j for arbitrary marks in an additive coefficient group. Recovery is required over **every nontrivial abelian group**. Distance four corrects one wrong read plus one flagged erasure; distance five corrects two wrong reads.

At distance four, exactly 24 marks must be known; with exactly those anchors **51 reads** are optimal, in three labeled banks. At distance five, exactly 39 marks must be known and **14 reads** are necessary and sufficient with those anchors. Only vertices 1,3,7 can then still be unknown.

## Complete distance-four tradeoff

| Known marks | Unknown marks | Minimum reads | Optimal anchor sets | Optimal labeled (anchor set, bank) pairs |
|---:|---:|---:|---:|---:|
| 42 | 0 | 0 | 1 | 1 |
| 41 | 1 | 4 | 18 | 30 |
| 40 | 2 | 7 | 21 | 60 |
| 39 | 3 | 10 | 34 | 138 |
| 38 | 4 | 13 | 65 | 317 |
| 37 | 5 | 15 | 2 | 18 |
| 36 | 6 | 18 | 11 | 69 |
| 35 | 7 | 21 | 35 | 189 |
| 34 | 8 | 23 | 1 | 4 |
| 33 | 9 | 26 | 5 | 18 |
| 32 | 10 | 29 | 18 | 82 |
| 31 | 11 | 32 | 53 | 297 |
| 30 | 12 | 34 | 2 | 8 |
| 29 | 13 | 37 | 9 | 50 |
| 28 | 14 | 40 | 23 | 121 |
| 27 | 15 | 42 | 1 | 2 |
| 26 | 16 | 45 | 2 | 9 |
| 25 | 17 | 48 | 2 | 10 |
| 24 | 18 | 51 | 1 | 3 |

At distance five, for 0,1,2,3 unknown marks the minima are 0,5,9,14, with respectively 1,3,1,1 optimal labeled pairs. The unique cheapest pair of unknown vertices is {1,3}; their common edge is charged once. No unknown is possible at distance six because the board's maximum degree is five.

## Why degree checks suffice at these thresholds

An unknown vertex of full degree below d must be anchored: changing that mark alone alters no more than its incident reads. For fixed anchors, the distance over C₂ is the minimum retained cut size of a nonempty support S of unknown marks. In every group changes with support S have nonzero differences on all of its crossing edges, so the C₂ criterion guarantees all groups. An edge between two known marks need not be read.

For d=4, the 18 possible unknowns are 1,…,15,22,23,24. Their induced square-sum graph is **2-degenerate**, with degree-at-most-two peeling order
```
4 5 6 7 2 8 9 10 11 12 13 3 1 14 15 22 23 24
```
Hence each subset S of at least two vertices spans at most 2|S|−3 edges (the last two vertices contribute at most one edge). A bank with sampled degree at least four at every unknown has at least 4|S|−2e(S)≥6 crossing reads on such a set. At d=5 the possible unknown graph has only edge 1–3. In either case all support cuts therefore meet the target as soon as the singleton degree constraints hold. A difference of weight exactly four or five respectively must be supported at just one vertex. This proof applies also when additional anchors shrink the unknown graph.

## Counting the optimal banks

For a chosen unknown set U, begin with every incident edge, Σ_(u∈U)deg_full(u)−e_full(U) reads. At d=4 the only ports with positive deletion budget are the degree-five vertices 1,3,7 in U, each with budget one. A deletion to an anchor spends just one port's budget, independently of the other ports. The only edge between two possible excess ports is 1–3, which consumes both budgets if dropped. Compare the best omission count with and without dropping that edge, adding tied counts. At d=5 no deletion is possible. At distance four with all 18 unknowns, the three maximizing deletion sets are {1–35,3–33,7–18}, {1–35,3–33,7–29} and {1–35,3–33,7–42}, each starting from 54 nontrivial reads.

Archive controls: [tournament rooting](https://github.com/eliottcassidy2000/math/commit/d10cf4dd6a0311427b4c003cb04651655e4ebc95) retains named ports rather than a cardinality; [marked Frobenius Smith depths](https://github.com/eliottcassidy2000/math/commit/54ccafc1194568f1fc2834ecd474c67d45d2d104) distinguish torsion requirements from a rational rank check; [the Paley winding budget](https://github.com/eliottcassidy2000/math/commit/e0705d8b6ee8c034606aa6cffe588f5f9c103ed1) supplies a distinct case where position matters and cut size counts actual edges. No Hamiltonicity or arithmetic surface is asserted.

```js
const E=[],deg=Array(43).fill(0);
for(let i=1;i<=42;i++)for(let j=i+1;j<=42;j++)if(Number.isInteger(Math.sqrt(i+j))){E.push([i,j]);deg[i]++;deg[j]++;}
const scan=(E,deg,k)=>{
 const V=Array.from({length:42},(_,i)=>i+1).filter(v=>deg[v]>=k),A=new Map(V.map((v,i)=>[v,i]));
 const high=V.filter(v=>deg[v]>k);
 const N=1<<V.length,B=Array(V.length).fill(0);
 for(const [u,v]of E)if(A.has(u)&&A.has(v)){B[A.get(u)]|=1<<A.get(v);B[A.get(v)]|=1<<A.get(u);}
 const pc=new Uint8Array(N),internal=new Uint8Array(N),sums=new Uint8Array(N);
 const ta=Array.from({length:V.length+1},()=>[999,0,0,null]);let density=[999,0];
 for(let m=0;m<N;m++){
 if(m){const b=m&-m,r=m^b,i=31-Math.clz32(b);pc[m]=pc[r]+1;internal[m]=internal[r]+pc[r&B[i]];sums[m]=sums[r]+deg[V[i]];}
 const kappa=k*pc[m]-2*internal[m];if(m){if(kappa<density[0])density=[kappa,0];if(kappa===density[0])density[1]++;}
 const H=high.filter(x=>m>>A.get(x)&1);
 const d=H.map(x=>deg[x]-pc[m&B[A.get(x)]]);
 const e=H.includes(1)&&H.includes(3)&&k===4;
 let max=d.filter(x=>x>0).length,n=d.reduce((a,x)=>a*(x||1),1);
 if(e){
 const j=H.indexOf(1),l=H.indexOf(3),D=d.filter((_,i)=>i!==j&&i!==l),score=1+D.filter(x=>x>0).length, count=D.reduce((a,x)=>a*(x||1),1);
 if(score>max){max=score;n=0;}if(score===max)n+=count;
 }
 const len=sums[m]-internal[m]-max,u=pc[m],row=ta[u];
 if(len<row[0])ta[u]=[len,0,0,V.filter((_,i)=>m>>i&1)];
 if(len===ta[u][0]){ta[u][1]++;ta[u][2]+=n;}
 }
 return {V,ta,density};
};
const result=[4,5].map(k=>scan(E,deg,k));
if(JSON.stringify(result)!=="[{\"V\":[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,22,23,24],\"ta\":[[0,1,1,[]],[4,18,30,[1]],[7,21,60,[1,3]],[10,34,138,[1,3,6]],[13,65,317,[1,3,6,8]],[15,2,18,[1,3,6,10,15]],[18,11,69,[1,3,6,8,10,15]],[21,35,189,[1,3,6,8,10,13,15]],[23,1,4,[1,3,6,10,12,13,15,24]],[26,5,18,[1,3,4,6,10,12,13,15,24]],[29,18,82,[2,3,4,5,11,12,13,14,22,23]],[32,53,297,[1,2,3,4,5,11,12,13,14,22,23]],[34,2,8,[1,2,3,4,5,11,12,13,14,22,23,24]],[37,9,50,[1,3,4,5,6,10,11,12,13,14,15,22,24]],[40,23,121,[1,2,3,4,5,6,10,11,12,13,14,15,22,23]],[42,1,2,[1,2,3,4,5,6,10,11,12,13,14,15,22,23,24]],[45,2,9,[1,2,3,4,5,6,7,10,11,12,13,14,15,22,23,24]],[48,2,10,[1,2,3,4,5,6,7,8,10,11,12,13,14,15,22,23,24]],[51,1,3,[1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,22,23,24]]],\"density\":[4,18]},{\"V\":[1,3,7],\"ta\":[[0,1,1,[]],[5,3,3,[1]],[9,1,1,[1,3]],[14,1,1,[1,3,7]]],\"density\":[5,3]}]")throw Error("anchor tradeoff");
```
