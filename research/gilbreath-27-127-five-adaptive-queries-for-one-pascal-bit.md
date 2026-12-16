# Five adaptive additions are optimal for the 27/127 Pascal bit

Retain all exact width-27 and width-127 overlap reads on the 151-site row. At most one report, old or new, may be wrong. To recover just the scalar Pascal overlap sum modulo two, **five extra adaptive exact interval queries are necessary and sufficient**. This differs from [nine for full reconstruction](https://github.com/eliottcassidy2000/math/blob/9b834a06c1da72f9535259ffb0eaeac0559767cd/research/gilbreath-27-127-cutoff-one-wrong-report-adaptive-optimum.md) and [seven for all palindromic targets](https://github.com/eliottcassidy2000/math/blob/14ee126380004e5ab6019bc3a3500011f96774fe/research/ramanujan_gilbreath_27_127_exact_adaptive_palindromic_repair.md). Only this one residue contribution is being read. Consecutive-prime behavior and the anchored wall height are not inferred.

## The charged paths and the upper bound

The prefix graph has two paths of 96 and 56 vertices. Put d_i=binom(151,i) mod 2 on their prefix vertices (the jumps of the weights binom(150,i)). Each path has even total vertex charge. Consequently its offset drops out, and on its edges the scalar is the XOR-weighted sum of the exact interval values, with edge label given by the cumulative charge along the path. The two paths have respectively 10 and 6 runs of label 1; the replay below computes them just from the widths.

First close the longer path by querying its endpoint interval. If the discrepancy is nonzero the error is spent. For an even discrepancy the target is unchanged. For an odd discrepancy the error labels around the cycle are the path labels plus a neutral label on the closing query, hence 20 cyclic changes. The [target-only cyclic theorem](https://github.com/eliottcassidy2000/math/blob/4096821950ef23172fdbb33ca0e4fb2e85e77508/research/gilbreath-adaptive-single-pascal-bit-series-class.md) needs four further queries. If the longer path checks clean, close the shorter path. It has 12 changes and needs at most three further queries upon a discrepancy. If both are clean, their weighted differences give the answer directly. No cross-path alignment is needed for this scalar.

## The lower bound counts charged components, not old bridges

Follow a clean transcript. Contract every maximal bridgeless block, preserving the bridges. An original bridge that still exists retains its original label: adding the first connection between the paths adds a neutral bridge, since each original path balances; subsequently the shore of a surviving bridge in this connecting tree does not change. Let T count connected components of the subgraph of **charged** bridge edges, ignoring isolated vertices. Initially T=16. It must end at zero: otherwise changing all prefix values by one on one side of a charged bridge changes the target and only that bridge's report. One may take the clean baseline to have large, widely separated increasing overlaps so all such shifts below still represent nonnegative increasing overlap tapes.

Consider the r-th new query, where the strategy has at most q queries total. If it contracts a bridge path, let m be the number of charged runs on the contracted path, including only its path edges. On an alternate transcript the first nonzero discrepancy occurs at this query, with magnitude one. Its candidates include an error at each bridge of the path, realized by shifting the nested corresponding shores, and an error at the new query (the unshifted candidate). All have used their one error. In circular order the binary target labels are the bridge labels plus a final zero for the new query; there are 2m changes. Any later interval tests an arc: its two endpoints are in nested shores for the old bridge candidates, and the unshifted candidate gives the baseline answer. For the lower bound a component not connected to that path can simply be kept at its baseline potential. The cyclic target-only theorem forces
```
m ≤ 2^(q−r) − 1.
```

Contracting a bridge path can decrease T by at most m+1 if the component is a path, and by at most m+3 once the two paths have been joined. Indeed at most m charged components meet charged edges on the path itself. Each additional component merged by the contraction must meet it by a charged arm off the path. There are at most two such arms in a path and at most four in a tree with four leaves; if any survive, they still form at least one charged component after contracting. Contracting edges cannot create new leaves in the bridge tree. A first cross query joins the two paths by a neutral bridge, leaves T unchanged, and is the only query that can join two components.

For q=4 and no cross query the greatest possible total drop in T is (7+3+1+0)+4=15. If the first cross query is at place 1, 2, 3, or 4, the respective upper bounds (using +1 beforehand and +3 afterwards) are 13, 15, 15, 14. All are less than 16. Thus four additions cannot work even allowing repeated queries and adaptive cross-path choices. The five-query construction above uses no cross-path query. The lower bound covers exact integer intervals even though the target is binary, because after the constructed discrepancy every further interval has only the two arc-test values.

## Address replay

```js
const N=151, adj=Array.from({length:N+1},()=>[]);
for(const w of [27,127])for(let i=0;i+w<=N;i++){
 adj[i].push(i+w);adj[i+w].push(i);
}
let seen=new Set(), paths=[];
for(let i=0;i<=N;i++)if(adj[i].length===1&&!seen.has(i)){
 let a=[],prev=-1,j=i;
 while(j!==undefined){a.push(j);seen.add(j);const k=adj[j].find(v=>v!==prev);prev=j;j=k;}
 paths.push(a);
}
const out=paths.map(a=>{
 let label=0, old=0, runs=0, ones=0;
 for(const i of a.slice(0,-1)){label^=+((i&N)===i);ones+=label;if(label&&!old)runs++;old=label;}
 if(label!==+((a.at(-1)&N)===a.at(-1)))throw Error("unbalanced");
 return [a.length,runs,ones];
});
if(seen.size!==152||JSON.stringify(out)!=="[[96,10,18],[56,6,6]]")throw Error(JSON.stringify(out));
console.log(out);
```
