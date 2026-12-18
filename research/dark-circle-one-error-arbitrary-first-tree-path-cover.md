# One wrong chord after an arbitrary first tree: an exact capacitated path cover

The [path-versus-star result](heraclitus-dark-circle-one-error-sharp-path-versus-star-first.md) has an exact extension to each prescribed first tree. Begin after the clean geometric anchor, with r≥4 unresolved side labels; compare all r−1 edges of a fixed noisy tree T first, with at most one wrong answer total and no physical pair reread.

**Criterion.** The remaining worst-case budget is the least K for which there is an ordered list P_1,…,P_K of tree paths, each using at least two edges, covering E(T), with
```
|P_j minus (P_1 ∪ … ∪ P_(j−1))| ≤ 2^(K−j)−1.
```
The list can finish early. There is no requirement that the new edges within each path be consecutive. This gives a direct subset dynamic program, with uncovered edges as the state.

## Why the criterion is necessary and sufficient

Gauge the provisional bits so the initial tree reads zero. On the branch of subsequent zero answers, any tree-edge fault still possible is an as-yet-uncovered edge. A new chord tests membership in its tree path. If that chord instead answers one, the possible fault sources are the newly covered tree edges plus this chord itself (the latter corresponds to a correct original tree). The error is spent on all those hypotheses. Since at most 2^(K−j) transcripts remain, this gives the capacity constraint. Ending on all zeros requires every tree edge covered.

For sufficiency, follow the capacity list until the first failed chord. A first failed chord at step j creates a cycle given by that chord and its tree path. Its candidate fault set is a subset of the cycle edges, including the chord; elsewhere every tree edge is correct. An extra chord between two cycle vertices compares membership in one of the arcs of this cycle, using the provisional observations on the cycle. For a candidate set of size at least four split off half, in cyclic order. Both sides contain at least two edges, so the new probe is not an existing cycle edge. For two or three candidates on a cycle of length at least four, pick a candidate edge next to a noncandidate edge and use their two-edge arc. This also splits as evenly as required. Thus binary search takes the ceiling of log₂ of the number of remaining hypotheses. If the cycle is a triangle, use a vertex outside it and the unique tree attachment vertex to the triangle. Probing from the outside vertex to the two other triangle vertices yields two distinct nontrivial tests, distinguishing the two tree faults and the chord fault; for two remaining hypotheses use whichever test distinguishes them. Any probe that splits current hypotheses has not been read before, since all earlier reads are constant on those hypotheses. In particular the path list may be assumed to introduce at least one uncovered edge whenever it queries; this prevents revisiting a chord on the all-zero branch. The capacity condition now proves the budget.

## Exact first-tree census

Enumerate all unlabeled trees by adding one leaf and deduplicating by a minimum rooted-parenthesis encoding. The following are counts grouped by the number of required extra reads:

| r | 3 | 4 | 5 | 6 | 7 |
|---:|---:|---:|---:|---:|---:|
| 4 | 2 | 0 | 0 | 0 | 0 |
| 5 | 2 | 1 | 0 | 0 | 0 |
| 6 | 0 | 6 | 0 | 0 | 0 |
| 7 | 0 | 10 | 1 | 0 | 0 |
| 8 | 0 | 19 | 4 | 0 | 0 |
| 9 | 0 | 34 | 12 | 1 | 0 |
| 10 | 0 | 61 | 40 | 5 | 0 |
| 11 | 0 | 101 | 113 | 20 | 1 |
| 12 | 0 | 136 | 329 | 80 | 6 |

In particular, on 12 unresolved labels a tree needs anywhere from four to seven extra reads; 136 of 551 first-batch shapes match the spanning path, while six cost as much as a star. These are adaptive post-batch budgets after fixing a clean geometric anchor, not universal nonadaptive chord-bank budgets.

```js
function key(g){function root(v,p){return "("+g[v].filter(u=>u!==p).map(u=>root(u,v)).sort().join("")+")"}return g.map((_,i)=>root(i,-1)).sort()[0]}
function expand(F){let M=new Map;for(const g of F)for(let v=0;v<g.length;v++){const h=g.map(a=>a.slice());h.push([v]);h[v].push(g.length);M.set(key(h),h);}return [...M.values()]}
function pc(x){let n=0;while(x){x&=x-1;n++}return n}
function solve(g){const N=g.length, paths=[];let ix=0;const eid=new Map;for(let a=0;a<N;a++)for(const b of g[a])if(a<b)eid.set(a*N+b,1<<ix++);for(let a=0;a<N;a++){function walk(v,p,s){if(v>a&&pc(s)>=2)paths.push(s);for(let u of g[v])if(u!==p)walk(u,v,s|eid.get(Math.min(u,v)*N+Math.max(u,v)));}walk(a,-1,0);}
const memo=new Map;function test(U,k){if(!U)return true;if(k<=1||pc(U)>2**k-k-1)return false;const id=U*32+k;if(memo.has(id))return memo.get(id);
let ok=false;const cap=2**(k-1)-1;for(let P of paths){const V=P&U;if(V&&pc(V)<=cap&&test(U^V,k-1)){ok=true;break;}}memo.set(id,ok);return ok;}
for(let k=2;k<=N;k++)if(test((1<<(N-1))-1,k))return k;throw Error("no answer");}
let trees=[[[]]],out=[];for(let r=2;r<=12;r++){trees=expand(trees);if(r<4)continue;let d={},examples={};for(const g of trees){let k=solve(g);d[k]=(d[k]??0)+1;examples[k]=g;}out.push([r,d]);}console.log(out);
```
