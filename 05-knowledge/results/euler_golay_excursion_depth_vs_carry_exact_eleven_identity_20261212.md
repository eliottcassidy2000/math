# An optimal two-carry identity expression must stay off center for eleven joins

Combine the [finite excursion-depth calculation](https://github.com/eliottcassidy2000/math/commit/c889ad4ab236f1a315e228f62b36688a807ab075), the [carry calculation](https://github.com/eliottcassidy2000/math/commit/24c50a2500c84d30d885aadaef10da63ecfa9e34), and the [two/three-factor coverage](https://github.com/eliottcassidy2000/math/commit/44c943d697937ec68cc8a9f3627c168d9731475e). These are different budgets: an off-center node records an absolute centroid, while a nonzero carry is the failure of the output centroid to equal the sum of its two inputs.

**Exact coverage by excursion length.** If off-center runs must be isolated, the set of all possible pair-factor root products is exactly S·S, with 1706 states. A noncentered root must have two centered children; a centered root already lies in S. Conversely all centered states have an isolated-excursion expression by the cited result, so their products are attainable with the same bound. With at most two consecutive off-center joins all 2047 states are reachable: use any representation as three factors from S; attach the first two and then the third. The earlier 1706/2047 multiplicative widths thus have an exact tree-excursion interpretation.

**The nonempty identity at minimum carry count.** It needs two carries, but among all two-carry expressions the maximum off-center run cannot be smaller than **11**. The following is a short exact certificate based on the two possible placements of the carry events.
- Any subtree with zero carries can be contracted to a single centered pair: only equal centered pair values can join without carry, and their square is another pair. Thus a tree with exactly one carry starts with a pair product of nonzero centroid and then grows along one path by adjoining pairs without changing that centroid. The number of off-center nodes on that path is one plus the number of such append steps.
- With two carries and a centered result, either the events are on the same branch (the second event returns to center), or they are in distinct subtrees whose opposite centroids sum to zero at a no-carry fork. Any zero-carry nodes after the return are appends of centered pairs. These cases exhaust the tree.

Use exponent base g=3 and the arrays c and pair from the [minimal-carry replay](https://github.com/eliottcassidy2000/math/commit/24c50a2500c84d30d885aadaef10da63ecfa9e34). The certificate below first does a BFS for the single-carry off-center paths and then tests the two return patterns:
```js
const arcs=(x,y)=>(x+y)%2047;
const dist=Array(2047).fill(Infinity), queue=[];
for(const x of pair)for(const y of pair){
 const z=arcs(x,y);
 if(c[z]&&dist[z]>1){dist[z]=1;queue.push(z);}
}
for(let i=0;i<queue.length;i++)for(const y of pair){
 const x=queue[i],z=arcs(x,y);
 if(c[z]===c[x]&&dist[z]>dist[x]+1){
  dist[z]=dist[x]+1;queue.push(z);
 }
}
const cap=Array(2047).fill(Infinity);
function put(z,v){if(c[z]===0&&v<cap[z])cap[z]=v;}
for(const x of queue){
 for(const y of pair)put(arcs(x,y),dist[x]);
 for(const y of queue)if(c[x]+c[y]===23)put(arcs(x,y),Math.max(dist[x],dist[y]));
}
for(let k=0;k<89;k++)for(let x=0;x<2047;x++)
 if(cap[x]<Infinity)for(const y of pair)put(arcs(x,y),cap[x]);
if(queue.length!==660||cap[0]!==11||dist[746]!==1||dist[1301]!==11)
 throw Error([queue.length,cap[0],dist[746],dist[1301]]);
```
The last propagation is complete since the remaining graph has only 89 centered vertices; a minimizing path can be simple.

An explicit optimal witness forks the exponent 746, made from 1248+1545, with exponent 1301, built by left-associating the following pair exponents modulo 2047:
```
898,1796,1545,312,1796,156,898,78,449,39,898,624.
```
The first branch has centroid 15, the second centroid 8 after its first join and throughout its eleven-node excursion. The final no-carry fork returns to 0 because 746+1301=2047 and 15+8=23. It uses 14 leaves, also the previously established minimum at two carries. Thus the shortest low-carry construction is forced to tolerate a long interval with the original center unresolved, despite the universal two-node excursion construction when the carry count is not minimized.
