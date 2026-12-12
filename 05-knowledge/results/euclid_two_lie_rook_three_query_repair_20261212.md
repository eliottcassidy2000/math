# Two lies: three-query repair after a cubic rook bank

Nemenyi's two-lie construction sharpens to `3mn/2+3` queries on every rectangle with an even side m≥4 and other side n≥6, including odd n. Queries compare two labeled cells in one row or column and may be repeated. Only the relative matrix is recovered. This is the exact worst-case repair overhead **for the fixed first bank below**, not an optimality claim over all fully adaptive strategies.

## Cubic, girth at least five, and no other cuts of size ≤4

In each row use the cycle of columns. On the cycle of rows take its two alternating perfect matchings A,B and use them in alternate columns. For n odd, use n−1 alternating columns followed by the antipodal matching on the rows. Each row-cycle adjacency has at least floor(n/2)≥3 parallel edges in the row quotient. Adjacent columns use edge-disjoint matchings, including the wrap, so a square using vertical and horizontal edges is impossible. The row cycles have length ≥6 and the columns are matchings, so there are also no triangles or pure-line squares.

A cut with no split rows costs at least 2 floor(n/2). One split row uses two horizontal crossings; any disagreement among the intact rows costs at least three more (their rows form a path). Thus every exceptional cell is in the split row and uses a vertical crossing, so at most two are exceptional. A pair must be adjacent because otherwise its cut has size six.

With two split rows and ≤4 crossings, every vertical edge must stay on its side, and each split row is a single cyclic interval. If the split rows are adjacent, the other rows form an intact path with one side. Exceptions are confined to alternate regular columns matched between the split rows (the antipodal matching cannot join adjacent rows), so each interval has size at most one. If the split rows are nonadjacent, each intact component is monochromatic. Opposite colors on the two intact components would force alternation in each split row along the regular columns, which already has at least five transitions. If the intact components have the same color, exceptional cells can occur only at the one special antipodal column, and only if it matches the two split rows. Three split rows exceed the budget. Thus the only small shores are singletons and adjacent pairs.

## Decoder

Fix a closest candidate y and let s≤2 be its discrepancies. A rival cut of size k must contain j of y's mismatches with s+k−2j≤2.

- s=0: y is unique.
- s=1: if uv is the mismatch, the only two rivals are the singleton flips u and v. Each has spent both lies; y can still lie once. Compare u and v separately to same-line cells outside {u,v}, normalizing by y's answers. Their two-bit patterns are 10 and 01; y is 00 with at most one error. If a rival pattern appears, repeat its positive query once to settle the tie.
- s=2: all candidates have spent both lies, and any rival crosses both mismatches. For disjoint edges its shore must be an adjacent pair that joins the two endpoint sets. There is at most one such joining edge: two sharing an endpoint would give a triangle, and two disjoint would give a square. Reask a mismatch. For intersecting edges vu and vw, the only possible rivals are {v} or {v,z}, where z is v's third neighbor (u,w are nonadjacent). Reask a mismatch and, if necessary, check z against a same-line cell outside {v,z}.

The three-query worst-case repair is necessary after this bank: a single discrepancy leaves y with one lie and both endpoint flips with none. Any depth-two binary tree needs at least 3+1+1 terminal strings for these three candidates, exceeding four. This remains true with unrestricted binary follow-up questions.

For arbitrary adaptive strategies the truthful-branch cut lower bound is 3mn/2. In fact 3mn/2 total is impossible. On that budget every truthful branch is exactly cubic; flip its final reply. The original input then has one lie remaining and both singleton flips of that final edge's endpoints are consistent with no lies remaining. This stronger argument also forces three more queries after such a transcript whenever a strategy has a truthful branch of length exactly 3mn/2. It does not force all optimal strategies to have a shortest truthful branch.

## Replay

Exhaustive deletions of one through four edges on 4×6, 4×7, 4×8, 6×6, 6×7 check 1,384,008 sets. Disconnecting counts were respectively 852, 1162, 1520, 1926, 2625; every small side was a singleton or an adjacent pair. The code also tests for triangles and squares.

```js
function trial(m,n){
const edges=[];for(let i=0;i<m;i++)for(let j=0;j<n;j++)edges.push([i*n+j,i*n+(j+1)%n]);
for(let j=0;j<n;j++){if(n%2&&j===n-1){for(let i=0;i<m/2;i++)edges.push([i*n+j,(i+m/2)*n+j]);}else for(let i=j%2;i<m;i+=2)edges.push([i*n+j,((i+1)%m)*n+j]);}
const adj=Array.from({length:m*n},()=>[]);edges.forEach(([a,b],i)=>{adj[a].push([b,i]);adj[b].push([a,i]);});
const small=[]; let tested=0,dis=0;
function check(rem,k){tested++;const seen=new Uint8Array(m*n);const sizes=[];for(let i=0;i<seen.length;i++)if(!seen[i]){const q=[i];seen[i]=1;for(let p=0;p<q.length;p++)for(const [z,l] of adj[q[p]])if(!seen[z]&&!rem.includes(l)){seen[z]=1;q.push(z);}sizes.push(q.length);}if(sizes.length>1){dis++;if(k<3||sizes.length!==2||Math.min(...sizes)>2)throw Error([m,n,rem,sizes]);}}
function rec(a,k){if(!k){check(a,a.length);return;}for(let i=(a.at(-1)??-1)+1;i<=edges.length-k;i++)rec([...a,i],k-1);}
for(let k=1;k<=4;k++)rec([],k);
for(const [a,b] of edges){if(adj[a].some(([x])=>x!==b&&adj[b].some(([y])=>x===y)))throw Error("triangle");for(const [x] of adj[a])if(x!==b)for(const [y] of adj[b])if(y!==a&&adj[x].some(([z])=>z===y))throw Error("4-cycle");}
return {m,n,E:edges.length,tested,dis};
}
console.log([[4,6],[4,7],[4,8],[6,6],[6,7]].map(([m,n])=>trial(m,n)));
```

Source: [Nemenyi's cubic-bank argument](https://github.com/eliottcassidy2000/math/blob/30e11f424829c3ce4077e058e085cec2b856b4b6/05-knowledge/results/nemenyi_opposite_observer_optimal_noisy_rook_probe_banks_20261212.md).
