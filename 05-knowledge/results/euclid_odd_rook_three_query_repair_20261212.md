# Two lies on odd-by-odd rook boards: also only three follow-up queries

For odd m,n≥5 the two-lie rook budget is between ceil(3mn/2)+2 and ceil(3mn/2)+3. The upper bound uses a fixed bank of exactly ceil(3mn/2) reads, after which the follow-up worst case is exactly three. This sharpens [the odd-by-odd constant-overhead result](https://github.com/eliottcassidy2000/math/blob/355a63c5aa3998d69da31a35423a1833a62c5a6d/05-knowledge/results/nemenyi_opposite_observer_optimal_noisy_rook_probe_banks_20261212.md) for two lies. Comparisons may be repeated and the overall complement is invisible.

Start with [the cubic bank](https://github.com/eliottcassidy2000/math/commit/01a0a66f2f901bc585e41a56e178519cdcb7ee87) on (m−1)×n. In each column subdivide any vertical edge at its last-row cell. In the last row use the alternating edge cover of the cyclic order 0,2,4,... modulo n, with a final edge covering the leftover cell. Each cover edge links nonconsecutive columns in the original step-one row cycles. The graph has one degree-four cell and every other degree is three.

The old cubic-bank argument extends to n=5. First, without a split row, two row-cycle interfaces already cost four; if only two are crossed their shore is a proper cyclic interval, which cannot be invariant under the antipodal matching. With one split row, disagreement among intact rows costs at least two, leaving no budget for vertical crossings; the split row's two neighbors then have opposite colors, and its four regular columns are forced to alternate, costing at least three. With two split rows the original reasoning still works: four alternating columns suffice for the nonadjacent case. The girth proof only needs horizontal cycles of length at least five.

There is no triangle or square. A short cycle with only one new cell would compress to an old short cycle (or use the very edge removed). Two new cells cannot share an old neighbor. A square containing an added-row edge would need an old horizontal edge between the chosen row labels of its endpoint columns, forbidden because the columns are nonconsecutive. The edge cover is just isolated edges and a single two-edge path, so cycles with three or more new cells are impossible at length four or less.

For any cut of size at most four, its restriction in the original bank has a smaller shore A empty or of size ≤2, and A has cut size three for one old cell and four for two. Let B be the accompanying new cells. Each subdivided edge contributes the old crossing count plus two if its old endpoints agree and its new cell disagrees. The new-row crossing count is added on top.

- If A is empty, then |B|≤2, and a two-cell cut can only be an adjacent pair by minimum degree three.
- If |A|=1, no plus-two penalty is affordable, so B can contain only the one possible subdivision neighbor.
- If |A|=2, there can be neither a plus-two penalty nor a new-row crossing. Thus B must be a union of edge-cover components and all its cells must touch A. Nonempty B would consist of exactly two cells joined by a cover edge, each touching a different vertex of A in a different column. But A is an adjacent old pair, so these two old cells would be in the same row, but the cover uses nonconsecutive columns so such an old edge does not exist.

So the only small shores are singletons and adjacent pairs, just as in the even construction. The same decoder works with the one degree-four cell: with one mismatch, only low-degree singleton rivals remain. With two disjoint mismatches, two candidate joining edges would make a triangle or square. With two mismatches meeting at v, if v has degree three minimality excludes the singleton, leaving only the possible pair with its third neighbor; if v has degree four, only the singleton is possible. Three follow-ups are necessary in the worst case for this fixed bank: a mismatch on a low-low edge leaves the closest candidate one lie, and the two endpoint flips no lies, requiring five length-two answer strings.

For the unrestricted lower bound, extend [Shannon's rollback argument](https://github.com/eliottcassidy2000/math/blob/330d8be23a709c5dd19a49e28f1858ca85aaafe2/05-knowledge/results/shannon_thin_rook_two_lies_three_query_repair_20261212.md). In general let L=ceil((e+1)N/2) with (e+1)N odd. Suppose the cap is L+e−1. On a truthful path the terminal minimum degree is at least e+1. Roll back every query after L: if an endpoint currently has degree e+1, invert this reply, making the original matrix viable with e−1 lies left and the singleton flip viable as well. With at most e−1 replies remaining one can follow the rival's truthful continuation, a contradiction. Thus removal preserves the degree bound. At prefix L there is just one degree-(e+2) cell. Invert reply L itself; at least one endpoint has degree e+1, so again the original and its singleton flip can share the entire rest of the transcript. This gives at least L+e for odd (e+1)N. For e=2 the remaining gap is +2 versus +3.

Literal 5×5 control: exhaust all 82,992 deletion sets of one through four edges. Exactly 899 disconnect, always separating a singleton or adjacent pair. Also checked absence of triangles and four-cycles.

```js
function trial(m,n){
const edges=[];for(let i=0;i<m;i++)for(let j=0;j<n;j++)edges.push([i*n+j,i*n+(j+1)%n]);
for(let j=0;j<n;j++){if(n%2&&j===n-1){for(let i=0;i<m/2;i++)edges.push([i*n+j,(i+m/2)*n+j]);}else for(let i=j%2;i<m;i+=2)edges.push([i*n+j,((i+1)%m)*n+j]);}
for(let j=0;j<n;j++){const k=edges.findIndex(([a,b])=>a%n===j&&b%n===j);const [a,b]=edges[k],z=m*n+j;edges[k]=[a,z];edges.push([z,b]);}
const c=Array.from({length:n},(_,j)=>m*n+2*j%n);
for(let j=0;j<n-1;j+=2)edges.push([c[j],c[j+1]]);edges.push([c[n-2],c[n-1]]);m++;
const adj=Array.from({length:m*n},()=>[]);edges.forEach(([a,b],i)=>{adj[a].push([b,i]);adj[b].push([a,i]);});
const small=[]; let tested=0,dis=0;
function check(rem,k){tested++;const seen=new Uint8Array(m*n);const sizes=[];for(let i=0;i<seen.length;i++)if(!seen[i]){const q=[i];seen[i]=1;for(let p=0;p<q.length;p++)for(const [z,l] of adj[q[p]])if(!seen[z]&&!rem.includes(l)){seen[z]=1;q.push(z);}sizes.push(q.length);}if(sizes.length>1){dis++;if(k<3||sizes.length!==2||Math.min(...sizes)>2)throw Error([m,n,rem,sizes]);}}
function rec(a,k){if(!k){check(a,a.length);return;}for(let i=(a.at(-1)??-1)+1;i<=edges.length-k;i++)rec([...a,i],k-1);}
for(let k=1;k<=4;k++)rec([],k);
for(const [a,b] of edges){if(adj[a].some(([x])=>x!==b&&adj[b].some(([y])=>x===y)))throw Error("triangle");for(const [x] of adj[a])if(x!==b)for(const [y] of adj[b])if(y!==a&&adj[x].some(([z])=>z===y))throw Error("4-cycle");}
return {m,n,E:edges.length,tested,dis};
}
console.log(trial(4,5));
```
