# At order 62, five deletions still cannot improve the 648-edge witness

Take the published [648-edge cap-two graph](https://github.com/eliottcassidy2000/math/blob/182db5da1ca1be095e65274c8a04a70ea6b9a436/research/erdos600_same_order_gain_through_sixty_one_local_degree_charge_20261214.md), the 27-line graph lifted with three-point fibers at 0,1,2,3,6,7,10,11 and two-point fibers elsewhere. Then **any legal cap-two graph obtained by deleting at most five witness edges and adding arbitrary other edges still has at most 648 edges**. This extends [Weil’s three-deletion certificate](https://github.com/eliottcassidy2000/math/blob/1edbf714362ecff96e0924098b5ccb6ab9613bda/research/weil_erdos600_648_witness_no_gain_under_three_deletions_20261214.md). It does not bound unrestricted F₂(62).

## Use the template ceiling to restrict the search, not the repair

An edge is exterior if its endpoints project either to the same old vertex or to nonadjacent old vertices. If a proposed repair has no exterior edge, every triangle belongs to one old page and [Hardy’s exact same-fiber upper bound](https://github.com/eliottcassidy2000/math/blob/2f4d9a917e371bc2724cdbf237f679c91df7a5bf/research/hardy_erdos600_sharp_unequal_81_and_62_lift_ceiling_20261214.md) already proves the result. Thus a winning repair must include an exterior edge. Use that edge to seed a small exhaustive branching computation; do not restrict what other edges may be added.

Let D be the set of removed *old* edges and let x be an original nonedge proposed for addition. If a final legal repair contains x, then the intermediate graph G−D+x, where all other additions are ignored, satisfies the upper page bound. We *do not* enforce the lower page requirement in the intermediate graph: other additions may give a page to an edge that initially has none.

For each x store the old two-edge paths between its endpoints. Every such path uses two distinct old edges, and the paths for different common neighbors are edge-disjoint. At radius r there is no need to consider any x with more than r+2 such paths. At a tentative deletion set D the obstruction is one of two kinds:

1. Three old two-edge paths to x survive. Delete at least one of the six spokes.
2. A surviving path to x includes an old edge e that still has both its original pages. Either delete one of the two path spokes, or delete a side in one of those two old pages. The six-edge union is again a mandatory hitting clause.

The clauses are complete for the upper bound on G−D+x, since the only new triangles contain x. Each clause is a **necessary** branch even in the presence of arbitrary further additions. At a successful smaller deletion set, fill the budget with arbitrary unused old edges; the upper constraint for x is monotone. Deduplicate the exact deletion sets. For each final D, test **all** original nonedges, not just exterior ones. A first-clause inverted index accelerates this test: any candidate that initially failed must have one edge of its first clause in D.

| Old edges removed | Deletion sets that admit any exterior candidate under the upper-only test | Histogram: number of individually compatible additions → number of sets | Maximum |
|---:|---:|---|---:|
| 0–3 | 0 | — | 0 |
| 4 | 432 | 1→392, 2→32, 3→8 | 3 |
| 5 | 281,968 | 1→230,752, 2→42,568, 3→8,096, 4→520, 5→32 | 5 |

At radius four every cross-page attempt strictly loses edges. At radius five the number of individual addition candidates is at most the removal budget. In the 32 equality cases, inserting all five of the individually compatible edges and checking the full lower and upper page counts gives zero legal graphs. Therefore every repair containing an exterior edge and deleting at most five old edges strictly loses edges. This proves the claim. The cheap cutoff is based on the **source graph’s** paths, not the ambient lift’s triangle count. The latter could discard valid rewiring.

## Archive transfers

- [July witness-point branching](https://github.com/eliottcassidy2000/math/blob/f9032eacbd4b4e2b8fcf9222b04343f21aee66fd/01-canon/theorems/THM-1180-sharper-level-bound-witness-branching.md) fixes a point that every feasible cover must cover. Here one exhibited overfull book supplies the mandatory clause; we need not branch on all edges or on all books.
- [March Vitali representatives](https://github.com/eliottcassidy2000/math/blob/9042281011c369b8c8e916daf519411aca86a2ce/05-knowledge/results/vitali_atom_s116h.out) distinguish the choice of a representative from the set of classes. Here different reasons for admitting an exterior edge can have the same deletion set. Count each set once; do not count certificates as repairs.
- [The CM density quantum and totient ladder](https://github.com/eliottcassidy2000/math/blob/80b90241a972656d608f8bfb70c03f4e55b38543/01-canon/theorems/THM-416-cm-density-quantum-totient-ladder.md) retain the divisibility condition of a simultaneous read rather than substituting an average. Here an individual upper-compatible addition is deliberately only a necessary read; joint realizability is not inferred from counting compatible edges.

## Standalone exact replay

```js
function seed62(S=[0,1,2,3,6,7,10,11]){
 const P=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)P.push([i,j]); 
 function old(u,v){if(u>v)[u,v]=[v,u];if(v<12)return u<6&&v>=6&&u!==v-6;if(u<12)return P[v-12].includes(u%6);return P[u-12].every(i=>!P[v-12].includes(i));}
 const idx=[];let r=0;for(let i=0;i<27;i++)idx[i]=Array.from({length:S.includes(i)?3:2},()=>r++);
 const A=[];
 for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)if(old(i,j))for(let k=j+1;k<27;k++)if(old(i,k)&&old(j,k)){
 const Q=[i,j,k].sort((x,y)=>idx[y].length-idx[x].length), s=Q.filter(v=>idx[v].length===3).length;
 for(let a=0;a<3;a++)for(let b=a+1;b<3;b++)idx[Q[a]].forEach((u,x)=>idx[Q[b]].forEach((v,y)=>{
 if(x===y&&a===0&&(b===1&&s>=1||b===2&&s===3))return;A.push([Math.min(u,v),Math.max(u,v)]);
 }));}
 return A;
}

function exteriorRadius(E,R=4){
const n=62,H=64,K=4096,A=new Uint8Array(K), all=[], idx=[], S=[0,1,2,3,6,7,10,11];
for(let i=0;i<27;i++)for(let j=0;j<(S.includes(i)?3:2);j++)idx.push(i);
const ls=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)ls.push([i,j]);
function old(u,v){if(u>v)[u,v]=[v,u];if(u===v)return false;if(v<12)return u<6&&v>=6&&u!==v-6;if(u<12)return ls[v-12].includes(u%6);return ls[u-12].every(i=>!ls[v-12].includes(i));}
const id=(u,v)=>Math.min(u,v)*H+Math.max(u,v);
for(const [a,b] of E)A[id(a,b)]=1;
for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)all.push(id(a,b));
const W=Array(K);for(const x of all){const a=x>>6,b=x&63;W[x]=[];for(let c=0;c<n;c++)if(A[id(a,c)]&&A[id(b,c)])W[x].push([id(a,c),id(b,c)]);}
const ext=all.filter(x=>!A[x]&&!old(idx[x>>6],idx[x&63])&&W[x].length<=R+2), seats=all.filter(x=>!A[x]&&W[x].length<=R+2);
const mp=new Set();
function issue(x,D){
 const live=W[x].filter(pair=>pair.every(q=>!D.has(q)));
 if(live.length>2)return live.slice(0,3).flat();
 for(const pair of live)for(const e of pair){const pg=W[e].filter(pp=>pp.every(q=>!D.has(q)));
 if(pg.length===2)return [...pair,...pg.flat()];
 }
 return null;
}
const inv=Array.from({length:K},()=>[]), open=[];
for(const x of seats){const o=issue(x,new Set());if(o===null)open.push(x);else for(const e of new Set(o))inv[e].push(x);}
for(const x of ext){
 let seen=new Set();
 const search=(D)=>{
 const key=[...D].sort((a,b)=>a-b).join();
 if(seen.has(key))return;seen.add(key);
 const bad=issue(x,D);
 if(!bad){
  if(D.size<R){for(const q of all)if(A[q]&&!D.has(q)){D.add(q);search(D);D.delete(q);}return;}
  mp.add(key);return;
 }
 if(D.size===R)return;
 for(const q of new Set(bad))if(!D.has(q)){D.add(q);search(D);D.delete(q);}
 };
 search(new Set());
}
const h={}; let max=0,args=null, equal=[];
for(const key of mp){
 const D=new Set(key.split(",").map(Number)), could=new Set(open);
 for(const e of D)for(const x of inv[e])could.add(x);
 const cand=[...could].filter(x=>!issue(x,D)).sort((a,b)=>a-b);
 h[cand.length]=(h[cand.length]||0)+1;
 if(cand.length===R&&R===5){const adj=(a,b)=>cand.includes(id(a,b))||(A[id(a,b)]&&!D.has(id(a,b)));let valid=true;for(const e of all)if(adj(e>>6,e&63)){let m=0;for(let k=0;k<n;k++)if(adj(e>>6,k)&&adj(e&63,k))m++;if(m<1||m>2){valid=false;break;}}if(valid)equal.push([[...D],cand]);}
 if(cand.length>max){max=cand.length;args={deletions:[...D],cand,exterior:cand.filter(x=>!old(idx[x>>6],idx[x&63]))};}
}
return {R,size:mp.size,candidates:h,max,args,equal};
}
const E=seed62();
const a=Array.from({length:62},()=>new Uint8Array(62));
for(const [u,v] of E)a[u][v]=a[v][u]=1;
const h=[0,0,0];
for(const [u,v] of E){let s=0;for(let k=0;k<62;k++)s+=a[u][k]&a[v][k];if(s<1||s>2)throw Error("seed");h[s]++;}
if(E.length!==648||h[1]!==48||h[2]!==600)throw Error("seed count");
const a3=exteriorRadius(E,3),a4=exteriorRadius(E,4),a5=exteriorRadius(E,5);
if(a3.size!==0 || a4.size!==432 || a4.max!==3 || a5.size!==281968 || a5.max!==5||a5.equal.length!==0)throw Error("radius");
console.log(a3,a4,a5);
```

## Sharp exterior frontier: 647, attained at one hub

Remove (7,18), (7,21), (7,28), (7,31) and add (0,7), (3,7), (7,9), in the zero-based vertex ordering of the replay. All three added edges are exterior to the original page host. Direct page counting gives 647 edges, with 52 one-page and 595 two-page edges. Thus **four deletions are necessary and sufficient to leave the original host**, and **647 is the exact maximum with any exterior edge and at most five deletions**. The example alters only the neighborhood of a single lifted vertex. It does not claim that every exterior attempt must concentrate at one vertex.

Independent comparison: [Hadamard’s connected-support certificate](https://github.com/eliottcassidy2000/math/blob/361f462ad99092a34b599865385409a2a713ca88/research/erdos600_order62_connected_repair_certificates_five_20261214.md) independently gives the no-gain theorem using connected deletion sets. The exterior-seeded calculation here identifies all relevant deletion sets for a cross-host gain and gives the sharp 647 frontier with a legal hub witness.

```js
const drop = new Set([466,469,476,479]);
const add = [7,199,457];
const graph = new Set(seed62().map(([u,v])=>64*u+v).filter(x=>!drop.has(x)));
add.forEach(x=>graph.add(x));
const code=(u,v)=>64*Math.min(u,v)+Math.max(u,v);
const counts=[0,0,0];
for(const e of graph){const u=e>>6,v=e&63;let pages=0;
 for(let k=0;k<62;k++)if(graph.has(code(u,k))&&graph.has(code(v,k)))pages++;
 if(pages!==1&&pages!==2)throw Error("bad hub");counts[pages]++;
}
if(graph.size!==647||counts[1]!==52||counts[2]!==595)throw Error("hub count");
```
