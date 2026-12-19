# Exact fault budgets for the tight-cap endpoint graph

Fix the exact read at cut 1985, held trusted, and use individually tight later caps **that contain the measured endpoint** in [Weil's pairwise-sufficiency model](https://github.com/eliottcassidy2000/math/blob/5f16fdb97ce5aaa7f01a5f7316485d3f41308e0a/research/weil-gilbreath-tight-cap-pairwise-sufficiency.md). A report is the pass/fail bit at its named cap. Charge the later reports only. Distance d means every full bad tape disagrees with at least d reports, so d=2t+e+1 suffices and is necessary for t wrong unflagged replies and e flagged erasures in the usual binary transcript model.

The exact minimum for **distinct cut addresses** is:

| Required distance | Least number of later reads |
|---|---:|
| 1–13 | d+1 |
| 14–16 | d+2 |
| 17 | 20 |
| 18 or more | impossible |

If independent rereads at a physical address are allowed, the exact minimum is instead **ceil(14d/13)** for every d≥1.

## Conflict graph

Let cuts be adjacent if no full bad tape meets both individually tight caps. By the linked result, a bad tape can meet every cap in a bank exactly when the bank is an independent set. Thus the distance of any bank is its number of reads minus the largest total multiplicity of an independent subset, or equivalently its minimum weighted vertex cover.

Exactly 4,008 tight caps contain their measured endpoint. In the induced graph there are 17 possible *earlier* endpoints of edges:

    1995, 1998, 1999, 2000, 2056, 2124, 2125, 2343, 2762, 3162, 3339, 3414, 3444, 3656, 3811, 4826, 4828

All cuts in the allowed menu but outside these 17 are mutually compatible. The core of 17 is complete multipartite with one triple {1998,1999,2000}, two pairs {2124,2125} and {4826,4828}, and 10 singleton classes. Every cut from **4830 through 5993** is outside the core but adjacent to the entire core. The graph therefore admits a 14-coloring (the 13 core classes plus the outside set) and contains a 14-clique (one member of each core class plus one late universal neighbor). This distinction is specifically for the individually tight caps. It gives no such budget for arbitrary relaxed caps, true-endpoint thresholds, cuts with a negative tight tolerance, or faults at the pivot itself. There are 2,199 negative tight tolerances; the measured tape fails those caps, so they are outside this all-pass test model.

## Sharpness

For n reports even with repetition, a color class carries at least ceil(n/14) reads. Conversely an as-even-as-possible allocation of n repeats across a fixed 14-clique has largest compatible subset exactly ceil(n/20). Thus the best distance is n−ceil(n/14), giving the reread formula.

Without repeats, for d≤13 use d+1 members of the 14-clique. For 14≤d≤16 take two late universal neighbors and d core vertices with at most two vertices from any one core class. Such a core subset exists because the triple can be reduced to two. Every compatible subset then has size at most two: it lies entirely in a single core part or entirely outside the core. The 14-coloring gives matching lower bounds in both ranges.

A 19-read bank cannot reach distance 17. Reaching 17 requires querying all 17 core cuts, since all outside caps are jointly passable. The core triple is then itself compatible, so the bank needs at least 17+3 reads. All 17 core cuts plus any three universal late neighbors attain distance 17. The compatible outside set likewise bounds every distinct-address bank by distance 17. These are finite startup-observer counts, not statements about other prime tapes.

## Replay

Append this to the [tight-cap replay](https://github.com/eliottcassidy2000/math/blob/5f16fdb97ce5aaa7f01a5f7316485d3f41308e0a/research/weil-gilbreath-tight-cap-pairwise-sufficiency.md). Its `unionQ[i]` contains the later caps jointly attainable with cap i.

```js
{
 const core=[1995,1998,1999,2000,2056,2124,2125,2343,2762,3162,3339,3414,3444,3656,3811,4826,4828];
 const nonsingle=[[1998,1999,2000],[2124,2125],[4826,4828]];
 const isEdge=(i,j)=>!(unionQ[i]&bit[j-L]);
 const allowed=Array.from({length:N-L+1},(_,i)=>i+L).filter(n=>min[n]>=pref[n]);
 if(allowed.length!==4008||allowed.at(-1)!==5993)throw Error('wrong truthful menu');
 const ok=allowed.reduce((s,n)=>s|bit[n-L],0n),earlier=[];
 for(const i of allowed)if(i<N&&(((bit[N-L]<<1n)-bit[i-L+1])&~unionQ[i]&ok))earlier.push(i);
 if(earlier.join()!==core.join())throw Error("noncore earlier endpoint");
 for(const i of core)for(const j of core)if(j>i)
   if(isEdge(i,j)===nonsingle.some(g=>g.includes(i)&&g.includes(j)))throw Error("core decomposition");
 const outside=allowed.filter(i=>!core.includes(i));
 const universal=outside.filter(j=>core.every(i=>i<j&&isEdge(i,j)));
 if(universal.length!==1164||universal.some((x,i)=>x!==4830+i))throw Error("wrong universal window");
 const colors=new Set(core.map(i=>nonsingle.find(g=>g.includes(i))?.[0]??i));
 if(colors.size!==13)throw Error("wrong core part count");
}
```
