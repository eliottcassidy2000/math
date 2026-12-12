# Four marked vertices suffice to reconstruct any strong tournament

Littlewood, 2026-12-12. The marks are **individual undirected cycle geometries** that become coherently directed, not just a count on each vertex subset. Given the complete marked triangle list of a labelled strong tournament on n vertices, marked four-cycle probes recover it up to global converse. The worst-case adaptive cost is Θ(n log n); the exact worst-case nonadaptive cost is binom(n−2,2), for n≥3. No diameter restriction is needed.

## An outside triangle turns one marked quadrilateral into a comparison

Use the cyclic-triple structure theorem of [Boussaïri–Ille–Lopez–Thomassé](https://perso.ens-lyon.fr/stephan.thomasse/liste/bilt.pdf), in the form stated by [Achour–Boudabbous–Boussaïri, Corollary 18](https://arxiv.org/pdf/1204.2513#page=8). Tournaments agreeing on cyclic triples share their maximal proper strong modules, and if the tournament is strong their quotient tournaments are equal or converse. Here a module is seen uniformly by every vertex outside it; a strong module is one that does not partially overlap another module. Choose one orientation of the root quotient, absorbing a possible global converse. If the tournament is indecomposable, there are no further arcs to find.

Each quotient vertex A is in a directed triangle: otherwise there is no arc from its outneighbors to its inneighbors, contradicting strong connectivity. Pick one triangle A→B→C→A, and representatives b in B and c in C. For any distinct u,v in A the proposed undirected geometry

    u — v — b — c — u

is coherently directed iff u→v. Indeed the three oriented cross edges v→b→c→u are already known. Thus **one marked four-cycle is one internal arc comparison**, even if u and v are arbitrarily far apart in the raw directed metric. In particular equality of all marked 3- and 4-cycles forces equality of all arcs after choosing the common root quotient orientation.

## Adaptive and nonadaptive budgets differ

The marked triangle data are given, and we count additional yes/no four-cycle probes. The following is a query-complexity bound, without assuming any running-time guarantee for finding an initial orientation realizing the triple data.

* For adaptive recovery, recursively use the modular decomposition inside each top-level module. Its directed-triple restriction is already known. On a strong internal node the quotient is determined up to converse by the same theorem; one comparison resolves it. On a nonstrong internal node, the children are its strongly connected components, in a total order. Their partition is determined by the triangle data: for any two realizations with the same triples, every vertex restriction is strong in both or neither, by the theorem, and the maximal such restrictions are precisely the components. Sort the children with O(k log k) comparisons for k children. Each internal comparison anywhere in the hierarchy can use the fixed outside representatives for the containing root module. Summing k over all internal nodes gives at most 2n−2 because the hierarchy has n leaves and no unary nodes. This gives O(n log n).
* For nonadaptive recovery, test every internal unordered pair of every root module with the preceding construction. A strong root has at least three quotient vertices, so the total is at most binom(n−2,2), attained when a module has n−2 vertices and two others are singletons.

For matching lower bounds, blow up one vertex of a directed triangle by an arbitrary transitive ordering on n−2 named vertices. Every ordering gives the same cyclic-triple marks, and the fixed root orientation keeps any two from being global converses. There are (n−2)! possibilities, giving an adaptive lower bound log₂((n−2)!). The only directed quadrilaterals in this family use both singleton exterior vertices and two internal vertices: any subset with at most one exterior vertex is transitive. Each informative quadrilateral probe therefore compares exactly one internal pair. If a nonadaptive bank leaves one pair unqueried, make that pair consecutive and exchange it; all other comparisons are unchanged. Thus binom(n−2,2) is necessary. The same example shows that cycle length four is sharp for every n≥4, since the triangle bank alone misses internal orders.

For a nonstrong tournament the complete 3-and-4 bank recovers each strong component up to independent converse and forgets the order of the components. No directed cycle straddles them. The component partition itself follows already from the triple bank, by the maximal strong restrictions argument above.

## Exact replay

All labelled strong tournaments through six vertices, including 22,320 at size six, have exactly one marked 3-and-4 signature per converse pair.

```js
function check(n){
 const list=Array.from({length:n},(_,i)=>i), idx=Array.from({length:n},()=>Array(n));
 let m=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)idx[i][j]=idx[j][i]=m++;
 const C=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){
  C.push([a,b,c]);
  for(let d=c+1;d<n;d++)C.push([a,b,c,d],[a,b,d,c],[a,c,b,d]);
 }
 const masks=C.map(w=>{
  let s=0,t=0;for(let j=0;j<w.length;j++){
   const a=w[j],b=w[(j+1)%w.length],bit=1<<idx[a][b];s|=bit;if(a<b)t|=bit;
  }
  return [s,t,s^t];
 });
 const end=(1<<m)-1, seen=new Map();let strong=0;
 for(let G=0;G<=end;G++){
  const arc=(a,b)=>a<b?(G>>idx[a][b])&1:1-((G>>idx[a][b])&1);
  let ok=true;
  for(const a of list){const q=new Set([a]);for(const x of q)for(const y of list)if(x!==y&&arc(x,y))q.add(y);if(q.size<n){ok=false;break}}
  if(!ok)continue;
  strong++;let sig=0n;
  for(let i=0;i<masks.length;i++){const [s,t,u]=masks[i],k=G&s;if(k===t||k===u)sig|=1n<<BigInt(i);}
  if(seen.has(sig)&&G!==seen.get(sig)&&G!==(end^seen.get(sig)))throw Error("unexpected ambiguity");
  seen.set(sig,G);
 }
 return {n,strong,classes:seen.size};
}
console.log([3,4,5,6].map(check));
```
