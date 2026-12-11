# Random CRT incompatibility graphs: capacity of one prime and a sharp bipartite budget

December 11, 2026. Use [Lagrange's rooted-forest representation](https://github.com/eliottcassidy2000/math/commit/4afab6f6f35d08fef7894d652ae39adbd9ecbd2c): one prime supplies a co-trivially-perfect spanning subgraph, and the minimal CRT prime budget is the edge-cover number by those subgraphs. On a triangle-free graph one prime supplies one biclique, plus isolates.

Write \(W(G)\) for the maximum number of edges carried by one prime without inventing a forbidden edge. For fixed \(0<p<1\), with high probability,
\[
 W(G(n,p))=\left(\frac{p}{1-p}+o(1)\right)n.
\]
Consequently a random \(n\)-vertex incompatibility graph needs at least \(((1-p)/2-o(1))n\) distinct primes even with arbitrary prime powers.

In the balanced bipartite random graph with \(n\) vertices on **each** side,
\[
 W(G_{\mathrm{bip}}(n,n,p))=(\max_{j\ge1}jp^j+o(1))n .
\]
In particular, for \(0<p\le1/2\) its minimum CRT budget is \((1+o(1))n\). One star per vertex of one side is asymptotically optimal, even when powers and unrestricted CRT choices are allowed.

**Related rectangle-cover work.** [Pourmoradnasseri and Theis (2017)](https://doi.org/10.37236/5576) study the same bipartite Boolean rectangle problem, including large rectangles and the (p=1/2) covering asymptotic referenced there. The bipartite paragraph here gives the fixed-(p) integer-sized calculation as a CRT corollary. The rooted-forest spine on general (G(n,p)) is a different capacity question; it allows more than one biclique in a single coordinate.

## Random common-neighbor bounds

Put \(L=\lceil4\log n/|\log p|\rceil\). A union bound for the two sides of \(K_{L,L}\) shows that with high probability there is no such biclique. Also, simultaneously for every vertex set \(S\) with \(j=|S|\le L\), there are at most
\(np^j+O(\sqrt n\log n)\) common neighbors. For fixed \(S\) this count is a binomial sum with at most \(n\) independent trials of probability \(p^j\); Hoeffding with a sufficiently large constant in the error beats the \(\exp(O((\log n)^2))\) choices. Use the same bound for subsets of either side of the bipartite model.

## A single spine pays for all large branches

Fix any co-trivially-perfect \(H\subseteq G\), and represent its complement by a rooted forest. While the current vertex set has more than \(3L\) vertices, delete an available isolate of \(H\) at zero additional edge cost. If the forest has multiple roots instead, their vertex sets form branches with all cross edges present in \(H\). There must be one branch of size at least \(L\) with fewer than \(L\) vertices outside it: otherwise there are two groups of branches of size at least \(L\) (if all branches have size below \(L\), accumulate them until the first group reaches \(L\), using fewer than \(2L\) vertices). This would give a forbidden \(K_{L,L}\).

Remove the small branches and call their vertices centers; continue on the large branch. Every earlier center is adjacent in \(H\) to every still-current vertex. At the moment of adding a center block the surviving branch has more than \(2L\) vertices. Hence fewer than \(L\) centers are ever added, or they and that surviving branch would form \(K_{L,L}\). Stop with at most \(3L\) vertices. Deleted isolates cost nothing except their edges to previously removed centers, already assigned there.

Order the centers by removal time, in arbitrary order within each block. The \(j\)-th center's edges to its surviving large branch are bounded by the common-neighbor count of the first \(j\) centers: that branch is adjacent to the entire block and all earlier centers. Center edges within their own block and edges in the final residue total \(O(L^2)\). Thus
\[
 |E(H)|\le \sum_{j=1}^{L}\big(np^j+O(\sqrt n\log n)\big)+O(L^2)
 \le \frac{p}{1-p}n+o(n).
\]
This upper bound is simultaneous for all rooted-forest encodings of \(G\).

For the matching lower bound fix a positive integer \(t\). With high probability the first \(\lfloor\sqrt n\rfloor\) vertices contain a \(t\)-clique: try disjoint \(t\)-sets. Write its vertices \(c_1,\ldots,c_t\). Every vertex outside that reservoir is connected in \(H\) to exactly the longest initial segment of the clique to which it is adjacent in \(G\), and to no other outside vertex. Use clique edges between the centers and isolate the other reservoir vertices. This is a one-prime subgraph: each prefix level first removes as isolates the vertices not reaching the next center, then joins that center as a singleton to the remaining branch. This recursive isolate/join decomposition is exactly a complement of a rooted forest. The random edges out of the chosen clique to the bulk are independent of its choice; for fixed \(j\le t\) the common neighborhoods have size \(np^j+o(n)\). Thus \(W(G)\ge n\sum_{j=1}^t p^j-o(n)\), and arbitrary fixed \(t\) proves the limit. For the stated lower bound on the number of primes, divide the overall edge count \((p/2+o(1))n^2\) by this capacity.

## Bipartite budget

No \(K_{L,L}\) means a biclique has a smaller side of size \(j<L\). Its edge count is at most \(j(np^j+O(\sqrt n\log n))\). The matching lower bound takes a fixed maximizing \(j\) and its common neighbors. For \(p\le1/2\), \(jp^j\le p\) for every \(j\) since \(j\le2^{j-1}\). The whole graph has \((p+o(1))n^2\) edges, while each prime covers at most \((p+o(1))n\) edges, and \(n\) stars cover everything. This concerns encoding budget, not the existence of a density for a general infinite family.

## Finite comparison

The isolate/join description also gives an exact dynamic program for \(W(G[S])\): maximize over removing one vertex as an isolate or over a complete-cross-edge bipartition, in which case add the two subproblem scores and all cross edges. The following computes that program for all 1,024 labelled five-vertex graphs and independently enumerates subgraphs using the forbidden induced \(P_4,2K_2\) test.

```js
const n=5, E=[], id=Array.from({length:n},()=>Array(n));
for(let u=0;u<n;u++)for(let v=u+1;v<n;v++){
  id[u][v]=id[v][u]=E.length;E.push([u,v]);
}
const pop=s=>s?1+pop(s&(s-1)):0;
function score(g){
  const W=new Int8Array(1<<n);
  for(let s=1;s<1<<n;s++){
    let best=0;
    for(let v=0;v<n;v++)if(s>>v&1)best=Math.max(best,W[s^1<<v]);
    for(let a=(s-1)&s;a;a=(a-1)&s){
      const b=s^a;if(a>b)continue;
      if(E.every(([u,v],i)=>!((a>>u&b>>v&1)||(a>>v&b>>u&1))||(g>>i&1)))
        best=Math.max(best,W[a]+W[b]+pop(a)*pop(b));
    }
    W[s]=best;
  }
  return W.at(-1);
}
function allowed(g){
  for(let w=0;w<n;w++){
    const d=Array(n).fill(0);
    E.forEach(([u,v],i)=>{if(w!==u&&w!==v&&(g>>i&1)){d[u]++;d[v]++;}});
    const sig=d.filter((_,j)=>j!==w).sort((a,b)=>a-b).join("");
    if(sig==="1111"||sig==="1122")return false;
  }
  return true;
}
let count=0;
for(let g=0;g<1<<E.length;g++){
  let best=0;
  for(let h=g;;h=(h-1)&g){
    if(allowed(h))best=Math.max(best,pop(h));
    if(!h)break;
  }
  if(best!==score(g))throw [g,best,score(g)];
  count++;
}
console.log(count);
```
