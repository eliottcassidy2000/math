# Exact robust-report budgets for a crossing sunflower of clock layers

2026-12-11. Use the [prime-layer cut criterion for clock reports](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923). A bank of simple pair reports must give minimum cut at least D in every required induced layer. For a genuinely crossing but structured family, the cost can be solved exactly without requiring the common intersection itself to be a clock layer.

Let the required layers be C∪A_i for i=1,…,t, where the nonempty petals A_i are pairwise disjoint and disjoint from the nonempty core C. Write c=|C|, a_i=|A_i|, and N=c+Σa_i. Assume there is no additional requirement on the core or the full union. These layer systems can be realized by distinct primes for different layers.

* For D=2k even, c≥D, and each a_i either 1 or at least D, the exact cost is **k(N+t−1)**.
* For D=2k even, c<D, and each a_i≥6D+c+2, the exact cost is **k Σ_i(c+a_i) − (t−1) binom(c,2)**.
* For all singleton petals and arbitrary D≤c, the exact cost is **ceil(D(c+1)/2)+(t−1)D**. At D=2 the first formula extends to c=1 whenever all layers are feasible.

## Wide core: share spanning paths, not a robust core

Let b_i be the number of report edges in C∪A_i not fully in C. The minimum degrees at the a_i petal vertices sum to at least 2ka_i; its pure-petal cut has at least 2k edges. Adding these inequalities gives b_i≥k(a_i+1). A single layer, say C∪A_1, requires at least k(c+a_1) edges by its degree sum. Adding the other b_i gives the claimed lower bound. Edges joining different petals count in no required layer and can be dropped.

For construction choose k edge-disjoint Hamilton paths on C with distinct endpoints across paths. These exist for c≥2k: take k edge-disjoint Hamilton cycles on a complete graph with c+1 vertices, and delete one special vertex from all of them. Use the classical odd and even [Walecki complete-graph decompositions](https://www-sop.inria.fr/members/Jean-Claude.Bermond/PUBLIS/ABS90.pdf). For each petal of size at least 2k take the same type of k paths. Join corresponding core and petal paths end-to-end into k edge-disjoint Hamilton cycles in that layer. A singleton petal simply closes every core path through its single vertex, without creating a repeated edge because the 2k core endpoints are distinct. Every cut crosses each Hamilton cycle at least twice, so the required cut size is 2k. The cost is k(c−1)+Σ_i k(a_i+1). The shared core is generally *not* itself 2k-edge-connected. When c=1 and D=2, each feasible layer can instead be an independent single cycle through the core vertex and its petal, giving the same formula.

## Narrow core: share its entire clique

If c<D, each of the t layers needs at least k(c+a_i) edges, and at most binom(c,2) edges can be charged to more than one layer. This yields the second lower bound. To attain it, decompose the core clique into k linear forests (include isolated core vertices and allow empty edge sets). For even c the usual Walecki Hamilton path construction already gives c/2 paths. For odd c=2m+1 write the vertices as ∞ and residues mod 2m. The Hamilton cycles through ∞ arise by closing the m paths with sequences j,j−1,j+1,j−2,j+2,…,j−m for j=0,…,m−1. Remove the first ring edge {j,j−1} from each cycle; those removed edges together form a single path on the residue ring. The remaining m spanning paths and that extra linear forest fit in k colors since c<2k. For c=1 take only isolated vertices.

On each petal choose k spanning paths with distinct endpoints as in the first construction. For each color, use one component of its core forest to close the two endpoints of the petal path, and insert all other core components into distinct interior edges of that petal path, replacing each such edge by a detour through the corresponding component. This turns each petal path into a Hamilton cycle on the layer. To make the cross edges simple across colors, forbid the 2k petal endpoints for all insertions. When inserting a component, also forbid petal vertices already adjacent to either of its two core endpoints in earlier colors. There are at most 4(k−1) such vertices; distinct components within a color have disjoint core endpoints. Across all forbidden vertices at most 2(6k−4) path edges are excluded, and at most c−1 further edges were already used for insertions. The stated a_i bound guarantees a free edge. The closure edges do not collide because their petal endpoints are distinct across colors and unused by insertions. Each layer is again a union of k edge-disjoint Hamilton cycles, now sharing exactly the full core clique.

## Singleton petals at arbitrary D

Take a minimum-size [Harary graph](https://pmc.ncbi.nlm.nih.gov/articles/PMC220921/) of cut size at least D on c+1 vertices. Its average degree is less than D+1, so some vertex has degree exactly D. Designate it as the petal, and clone that vertex's neighbor set for every other petal without adding edges between clones. Every required layer is isomorphic to the first. The lower bound is the minimum cost of the first layer plus D edges incident to each other petal. No prime layer mixing or common-clock connectivity beyond the stated layers has been assumed.

## Finite replay for the wide-core construction

The example generator uses even core and nonsingleton petal sizes. The code checks exact spanning and edge-disjointness, hence the required cut certificate, for 40 banks.

```js
function paths(n,k,start=0){
 if(n%2||n/2<k)throw Error("even replay size");
 const mod=x=>(x%n+n)%n;
 return Array.from({length:k},(_,j)=>[j,...Array.from({length:n-1},(_,i)=>mod(j+(i%2?1:-1)*Math.ceil((i+1)/2)))].map(v=>v+start));
}
const edge=(a,b)=>a<b?a+","+b:b+","+a;
function check(k,c,pets){
 const C=paths(c,k), global=new Set();let off=c;
 for(const a of pets){
  const A=a===1?Array.from({length:k},()=>[off]):paths(a,k,off);
  const local=new Set();
  for(let i=0;i<k;i++){
   const ring=C[i].concat(A[i]);if(new Set(ring).size!==c+a)throw Error("not Hamilton");
   for(let j=0;j<ring.length;j++){
    const e=edge(ring[j],ring[(j+1)%ring.length]);if(local.has(e))throw Error("not disjoint");local.add(e);global.add(e);
   }
  }
  off+=a;
 }
 if(global.size!==k*(off+pets.length-1))throw Error("wrong report count");
}
for(let k=1;k<=8;k++)for(let c=2*k;c<=2*k+8;c+=2)check(k,c,[1,2*k,2*k+2,1]);
console.log("40 exact sunflower banks");
```
