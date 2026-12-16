# Detecting, locating the band, and recovering the cut: exact physical Petersen budgets

[Sound detection in physical cut banks](https://github.com/eliottcassidy2000/math/blob/36cddbb7e51484214d98fff655834b9c95e2f637/research/moore-physical-cut-one-lie-exact-petersen-budget.md) separates cubic boards from odd cycles. Now distinguish three outputs: whether a cut exists, which band has it (or none), and exactly which nonempty cut it is (up to the unavoidable complement of its vertex set). The unknown is zero or one cut in exactly one of G disjoint copies. Each edge is a distinct physical bit, never read twice.

| Board and error budget | Detect | Locate band | Recover full cut |
|---|---:|---:|---:|
| K4, one wrong report | 4G+2 | 4G+2 | 4G+2 |
| Petersen, one wrong report, G=1 | 12 | 12 | **13** |
| Petersen, one wrong report, G≥2 | 11G+1 | 11G+1 | **11G+1** |
| Icosahedron, two wrong reports | 18G+3 | 18G+3 | not asserted here |

The Petersen result is a batching gain, not independent repetition: a second block absorbs the one-read penalty for identifying the entire cut.

## Band location

For one lie, use the marked-copy completion in the detection proof **before reading elsewhere**. Two positives in that copy identify its band, since zero there could not give both. If all the completion reads are zero, the marked-cut criterion excludes every cut in that copy, so that positive has consumed the lie. Every other copy can now be tested by a connected tree, and the first nonzero there identifies the band. The budgets are identical to those for detection. For K4 the completion reads all six edges, whose full cut code has minimum distance three, so decoding on the marked board already identifies its cut if any. If it is zero, the trees identify the other cuts with no remaining lie. This proves the K4 full-cut result.

For two lies, the [icosahedral backbone](https://github.com/eliottcassidy2000/math/blob/b5f747df927216e72c3ca57fa8e5000ba30c2f38/research/heraclitus_icosahedral_cut_two_bad_reads_exact_many_bands.md) has edge connectivity three in each band. Two distinct-band nonzero words restricted to that bank have distance at least six; hence there is never more than one compatible nonzero band, even if three or more positives already decide nonzero. Run the same finishing policy and output its unique compatible band.

## Exact single-board Petersen recursion

For an edge set Q, the binary restriction of the cut code of Petersen is the cut space of (V,Q). Its orthogonal checks are the fundamental cycles of a spanning forest. Assign each queried edge its check column σ(e). The syndrome of the returned pattern is the XOR of its edge columns. A feasible syndrome under one lie is exactly 0 or a column σ(e). The number of admissible error masks is one for the no-lie mask if its syndrome is zero, plus one for every edge of that syndrome. For each such mask there are 2^(c−1) true cuts of the full Petersen graph inducing the repaired restriction, where c counts components of (V,Q). Distinct masks give different restrictions and cannot recover the same cut. Thus the stopping test is exactly: c=1 and the syndrome has a unique error mask.

Two received prefixes with the same syndrome differ by a restricted cut word. Adding the corresponding full cut word permutes the hypotheses and relabels future answers, so the remainder has the same optimal value. It suffices to use just one representative, 0 or a singleton, for each feasible syndrome. For a new edge, extend the representative by 0 and 1, compute the new syndromes, discard infeasible children, and take the minimax value. This is a complete recursion, including interleaved orders and early stopping. The exact replay below gives 13, using 49,338 nonterminal memo entries.

## How two Petersen boards save the extra read

In the edge numbering of the replay an ordinary full-recovery schedule has zero path 0,1,2,3,4,5,6,8,9,13,10. After the first positive its full-cut minimax completion fits 13 total reads. Its zero certificate needs 11.

A second, **held** schedule has zero path 0,1,2,3,4,5,8,9,10,13,6. It allows 14 total reads if a positive arrives before its last scheduled edge, but has an important different last-edge behavior: if the first positive is on its eleventh scheduled edge 6, one more read suffices for full recovery. Its first ten edges are connected. Both schedules and all their positive costs are verified below.

For G≥2, run the ordinary scheme on the first G−2 copies until a positive appears. On the last two, run the held copy for ten reads before touching the ordinary copy. If the held copy is still all zero, postpone its eleventh read, and finish the ordinary copy. If that copy has any positive, it can be fully decoded in at most 13, giving at most 23 across these two copies. If it decodes to zero, its positive consumed the lie and the connected ten-edge bank already determines the held cut exactly (zero in this branch). If the ordinary copy is all zero after eleven, return to the held copy: read its eleventh edge, then at most one additional read. Again the pair costs at most 23.

For a positive in any earlier copy j, finish it first. If it is in fact zero, use nine tree edges per remaining copy to determine all their cuts without another lie. A positive in the held copy before its deferral costs at most 14 in that copy plus nine in the last, also at most 23. Thus the entire budget for G≥2 is 11G+1, the known detection lower bound. The spare read at a marked copy is shared across the bank rather than replicated.

## Replay (Node)

```js
const E=Array.from({length:5},(_,i)=>[[i,(i+1)%5],[i,5+i],[5+i,5+(i+2)%5]]).flat();const N=10,V=1<<E.length,M=Array(V);let calls=0;
function pc(a){let s=0;for(;a;a&=a-1)s++;return s}
function info(Q){if(M[Q])return M[Q];const par=Array.from({length:N},(_,i)=>i),ed=Array.from({length:N},()=>[]),rt=u=>par[u]===u?u:par[u]=rt(par[u]);let S=Array(E.length).fill(0),tree=0,comp=N,h=new Map();for(let i=0;i<E.length;i++)if(Q>>i&1){let [u,v]=E[i];if(rt(u)!==rt(v)){par[rt(u)]=rt(v);tree|=1<<i;comp--;ed[u].push([v,i]);ed[v].push([u,i]);}}function path(u,t,parent){if(u===t)return 0;for(const [v,i] of ed[u])if(v!==parent){let x=path(v,t,u);if(x>=0)return (1<<i)|x;}return -1;}
for(let i=0;i<E.length;i++)if((Q>>i&1)&&!(tree>>i&1)){const p=path(E[i][0],E[i][1],-1)|1<<i;for(let j=0;j<E.length;j++)if(p>>j&1)S[j]|=1<<i;}
h.set(0,[0,1]);for(let i=0;i<E.length;i++)if(Q>>i&1){const s=S[i],x=h.get(s);if(x)x[1]++;else h.set(s,[1<<i,1]);}
return M[Q]={S,h,comp,value:new Map()};}
function solve(Q,y){const s=info(Q);let syn=0;for(let i=0;i<E.length;i++)if(y>>i&1)syn^=s.S[i];let f=s.h.get(syn);if(!f)return -100;if(s.comp===1&&f[1]===1)return 0;if(s.value.has(syn))return s.value.get(syn)[0];calls++;let win=99,at=-1;for(let e=0;e<E.length;e++)if(!(Q>>e&1)){const p=1<<e,n=Q|p;const a=solve(n,f[0]),b=solve(n,f[0]|p),d=1+Math.max(a,b);if(d<win){win=d;at=e;}}s.value.set(syn,[win,at]);return win;}
const full=solve(0,0);

if(full!==13 || calls!==49338)throw Error("single-board cost");
function replay(order,want){
 let Q=0;const result=[];
 for(const e of order){Q|=1<<e;result.push(solve(Q,1<<e));}
 if(String(result)!==String(want))throw Error("positive costs");
 if(info(Q).comp!==1||info(Q).h.get(0)[1]!==1)throw Error("zero certificate");
 return Q;
}
replay([0,1,2,3,4,5,6,8,9,13,10],[12,11,10,9,8,7,6,5,4,3,2]);
const held=[0,1,2,3,4,5,8,9,10,13,6];
replay(held,[12,11,10,9,8,7,6,5,4,4,1]);
const prefix=held.slice(0,10).reduce((m,e)=>m|1<<e,0);
if(info(prefix).comp!==1)throw Error("held tree");
```

**Archive bridges.** The [two-hop graph fingerprint](https://github.com/eliottcassidy2000/math/commit/4ddc7e507804daab534c92bf4e5f86cf39638fbc) separates cheap decision evidence from complete graph identification; here the exact quotient tests how much a prefix says about a cut. [Chebyshev alternation](https://github.com/eliottcassidy2000/math/commit/d9d355f84ba46ed041d94dbb0f580626497075dc) focuses a minimax comparison on its binding branches, as in balancing the last-positive and early-positive schedules. The [triangular Ferrers corner](https://github.com/eliottcassidy2000/math/commit/78ff37abc0ae8dc727c69ccabc9683a8380a8e4c) changes a global budget by leaving one marked boundary for the second phase; here one deferred physical edge makes the full-cut cost meet the detection bound.

These results are for physical graph cuts, not literal Collatz threshold rails or a proof of descent.
