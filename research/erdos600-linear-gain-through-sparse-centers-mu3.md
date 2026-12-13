# A linear cap-two gain in the three-witness benchmark

Start with the [single clean panel](https://github.com/eliottcassidy2000/abstract-structures/commit/e0c61727fc52c1fa4442641da14dbe60e7c58b06), the [endpoint-cover atlas](https://github.com/eliottcassidy2000/math/commit/8cfaecf4afdc7f360f43c9148d1ad9d7d6c9dbaf) and the [Petersen patch-packing example](https://github.com/eliottcassidy2000/math/commit/e54430a18ab2f99600da52f9fa91c9c34288a5d7). Disjoint copies do not come for free in a dense original host. Here sparse random centers suffice: their neighborhoods may intersect, but two repairs rarely spend the same old page slot.

**Theorem.** Suppose G is k-regular on n vertices, k≥2, every edge has exactly one triangle, and every nonedge has codegree either zero or three. Then there is a graph on the same vertices with every edge in one or two triangles and at least
```
|E(G)| + n(1−1/k)^k (k−2)/(4k) − 8n/k − 4n/k²
```
edges. In particular the gain is at least `(1/(4e)−o(1))n` as k→∞. This covers the regular positive-codegree-three benchmark, not the full bounded-gap setting of [Erdős #600](https://www.erdosproblems.com/600).

More generally, for each oriented old edge x→a, let b complete its unique triangle. Call y in N(a)−{x,b} usable if c(x,y)=3 and if every residual witness w in N(x)∩N(y)−{a} satisfies c(a,w)≤3. Define η to be the fraction of usable triples among the nk(k−2) choices. In an arbitrary regular one-page graph, multiplying only the positive term of the bound by η proves the corresponding estimate. Thus any fixed positive density of these marked panels already makes a linear gain; uniform codegree three is sufficient, not necessary.

## Select sparse centers

Provisionally mark each vertex independently with probability δ=1/k. Keep a marked vertex x only if no neighbor was marked. Independently of all marks, every x picks a uniformly random a∈N(x), and uses its unique triangle xab. Delete the triangle of each kept center. The center set X is independent, and all deleted triangles are edge-disjoint since every edge originally has one page. Deletion leaves every surviving old edge with its old triangle.

Fix a kept x and its chosen a. The usable y are nonadjacent to x. Each has exactly two residual witnesses after deletion of xab, before considering any other deletion. The old subgraph on these y has maximum degree one (it is in the link of a). Each residual witness w is nonadjacent to a (otherwise xa has another common neighbor besides b). Since a and w already share x, the bound c(a,w)≤3 permits at most two usable y to use w. So the graph of adjacency or shared-witness conflicts on the usable y has maximum degree at most three. Pick an independent set at least a quarter of its size, depending only on x and a. The expected gross number of proposals is at least nδ(1−δ)^k η(k−2)/4. The expected cost of all deleted triangles is at most 3nδ.

## Charge only conflicts that really occur across centers

1. Drop proposals with leaf y in X. The witness coordinates w are already outside X because w∈N(x). Even counting provisional marks before thinning, the expected number dropped is at most nδ²(k−2).
2. Drop proposals if a needed leaf–witness edge yw was deleted. Neither endpoint can be a kept center at this step. Only the third vertex of the unique old triangle on yw could delete it, by selecting that triangle. This vertex is not x. The probability it is provisionally marked and picks that triangle is at most δ·2/k. There are two such edges per proposal, giving loss at most 4nδ²(k−2)/k in expectation. A needed edge xw is safe: no other kept center is adjacent to x, and the deleted triangle at x did not use w.
3. If two remaining proposals charge the same old leaf–witness edge uv, discard one of them. For fixed uv, there are at most 2k possible centers of such proposals, using either endpoint as witness and the other as leaf. At any fixed center there is at most one possible direction (a center sees the witness and misses the leaf). For that proposal to occur, the center must be provisionally marked and pick its deleted neighbor a from at most two other witnesses for the candidate edge. Its probability is at most 2δ/k. For different centers these events before thinning are independent. Hence the expected number of conflicting proposal pairs on uv is at most 8δ², and their total over all old edges is at most 4nkδ².

The surviving new edges each receive two pages. No triangle contains two new edges: if they share a center, their leaves were individually chosen independent; if they share a leaf, the centers are independent. Old xw edges are not shared between different centers, and cannot be leaf–witness edges. Within a center their charge occurs at most once by construction. Between centers the only remaining potential duplicate charge was a leaf–witness edge, eliminated in step 3. Every surviving old edge therefore stays within cap two. Summing expectations at δ=1/k gives the stated formula. The random proof guarantees one successful realization; it does not assume concentration or disjoint neighborhoods.

## Replay

The small Petersen/Kneser benchmark KG(6,2) verifies legality across sampled overlapping patches (the asymptotic lower bound is vacuous at this small degree).
```js
function test(){
 const V=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)V.push((1<<i)|(1<<j));
 const n=V.length,G=V.map((s,i)=>V.flatMap((t,j)=>i!==j&&!(s&t)?[j]:[])),E=new Set();
 const key=(i,j)=>Math.min(i,j)*n+Math.max(i,j);
 for(let i=0;i<n;i++)for(const j of G[i])E.add(key(i,j));
 let d=912345678;const rand=k=>{d=(Math.imul(d,1664525)+1013904223)>>>0;return d%k;};
 for(let rep=0;rep<256;rep++){
  const trial=G.map(()=>rand(6)===0), X=trial.map((yes,x)=>yes&&G[x].every(y=>!trial[y])), del=new Set(),cand=[];
  for(let x=0;x<n;x++)if(X[x]){
    const a=G[x][rand(6)],b=G[x].find(y=>G[a].includes(y));
    for(const e of [[x,a],[x,b],[a,b]])del.add(key(...e));
    const local=[],used=new Set();
    for(const y of G[a])if(y!==x&&y!==b){
      const W=G[x].filter(w=>w!==a&&G[y].includes(w));
      if(W.length!==2)throw Error('panel');
      if(local.every(z=>!G[y].includes(z))&&W.every(w=>!used.has(w))){
       local.push(y);for(const w of W)used.add(w);cand.push([x,y,W]);
      }
    }
  }
  const S=new Set([...E].filter(e=>!del.has(e))),used=new Set();
  for(const [x,y,W] of cand)if(!X[y]&&W.every(w=>!del.has(key(y,w))&&!used.has(key(y,w)))){
   S.add(key(x,y));for(const w of W)used.add(key(y,w));
  }
  for(const e of S){
    const i=Math.floor(e/n),j=e%n;
    const p=V.filter((_,w)=>w!==i&&w!==j&&S.has(key(i,w))&&S.has(key(j,w))).length;
    if(p<1||p>2)throw Error([rep,i,j,p]);
  }
 }
}
test();
```
