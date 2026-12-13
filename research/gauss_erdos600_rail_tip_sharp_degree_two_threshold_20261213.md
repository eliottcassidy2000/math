# Two-rail spoke saturation: a sharper list threshold, exact at degree two

Start from [Riemann's exact capacity and list-color equivalence](https://github.com/eliottcassidy2000/math/commit/f7791a4792c24e17d4d8113c489f6d83ee02b299), the [private-tip list-coloring atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/51bc55950cfbc3107605d327a9dd96155a25f64f), and the [reciprocal-contact origin](https://github.com/eliottcassidy2000/math/commit/80892749098a22ff64ba748c578efa424ca122e8). Let H be a one-page base of order n, m edges and maximum degree Δ, duplicated into two rails with matched rungs and one independent private tip per rung. Work in that bare host. Saturating the bound 4m+2n on additions in the tip-only no-deletion menu is equivalent to an induced-matching coloring of the support edges, where the original tip label x is forbidden if either endpoint touches or equals a copy of x. The previous sufficient order was 2(Δ+1)²+1.

**Theorem.** If Δ>=2, it suffices that n>=2Δ(Δ+1). For Δ=2 this is necessary and sufficient, so the exact threshold is 12 (even with isolated base points). If Δ=0, saturation needs exactly n>=2 unless the board is empty.

## Retain edge type before charging the list
For a support edge e=uv let C be the union of the two closed neighborhoods of its endpoints in the two-rail support. Every support edge other than e meeting C is a color conflict; the prohibited original tip labels are precisely the base projections of C. Bound their sum and greedily color.

**Rail edge.** The neighborhood union in its own rail projects to S=N_H[u]∪N_H[v], of size s=d(u)+d(v)-1, since the edge uv has precisely one common neighbor. In the opposite rail C consists only of the two copies of u and v. The number of own-rail edges incident to S is Σ_(x∈S)d(x)-e_H(S); the opposite-rail incidence and the rung incidence both equal s. Thus conflicts plus forbidden labels is at most

    Σ_(x∈S)d(x)-e_H(S)+3s-1.

Every triangle through either endpoint lies entirely in S. Their incidence families overlap in exactly the old page of uv, and their edges are disjoint. Hence e_H(S)>=3((d(u)+d(v))/2-1)=3(s-1)/2. The charge is at most (Δ+3/2)s+1/2 ≤ 2Δ²+2Δ-1.

**Rung.** C is two copies of S=N_H[x], s=d(x)+1. Each rail contributes Σ_S d-e_H(S), the rung count is s, and the forbidden projection also has size s. Since every vertex in the link of x has exactly one partner, e_H(S)=3d(x)/2. Thus conflicts plus forbidden labels is at most

    2Σ_S d - 2e_H(S)+2s-1 <= (2Δ-1)d(x)+2Δ+1 <= 2Δ²+Δ+1.

For Δ>=2 this also is at most 2Δ²+2Δ-1. Therefore at the stated order a color remains, even in arbitrary greedy edge order and without counting colors twice in our favor.

## Sharpness at the first nontrivial degree
A degree-two one-page base is a disjoint union of triangles and isolated vertices, with a triangle present when Δ=2. Its two copies and their rungs give one triangular prism. Every two of that prism's nine support edges either share an endpoint or have adjacent endpoints, so the induced-matching conflict graph on them is the complete graph on nine names. For each of those nine edges, all three original tip labels of the prism are forbidden. Consequently a necessary condition for saturation is n-3>=9. This is also sufficient by the theorem and sharp even for a base with just a triangle and nine isolated points. For Δ=0 the support is disjoint rungs, so assigning their new pages is precisely a derangement of their tip labels.

## Replay at the improved bound
The greedy program checks every old support page and every spoke. At thresholds 12,40,84 it inserts respectively 36,152,348 spokes for a triangle, the 3-by-3 rook graph, and the 15-site Kneser doily, padded with isolated base vertices.
```js
function verify(n,S){
 const E=[...S,...S.map(([a,b])=>[a+n,b+n]),...Array.from({length:n},(_,i)=>[i,n+i])];
 const P=Array.from({length:2*n},()=>new Set());
 function add(H,u,v){H[u].add(v);H[v].add(u);}
 for(const [u,v] of E)add(P,u,v);
 const H=[...P.map(x=>new Set(x)),...Array.from({length:n},()=>new Set())];
 for(let i=0;i<n;i++){add(H,i,2*n+i);add(H,i+n,2*n+i);}
 const pool=Array.from({length:n},()=>new Set());
 for(const [u,v] of E){
  const N=new Set([u,v,...P[u],...P[v]]),bad=new Set([...N].map(x=>x%n));
  const color=pool.findIndex((V,i)=>!bad.has(i)&&![...V].some(x=>N.has(x)));
  if(color<0)throw Error("greedy failure");
  pool[color].add(u);pool[color].add(v);add(H,u,2*n+color);add(H,v,2*n+color);
 }
 const pages=(u,v)=>[...H[u]].filter(w=>H[v].has(w)).length;
 if(E.some(([u,v])=>pages(u,v)!==2))throw Error("support");
 for(let i=2*n;i<3*n;i++)if([...H[i]].some(j=>pages(i,j)!==1))throw Error("spoke");
 return 2*E.length;
}
const K3=[[0,1],[1,2],[2,0]];
const rook=[];for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)if(Math.floor(i/3)===Math.floor(j/3)||i%3===j%3)rook.push([i,j]);
const pairs=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pairs.push((1<<i)|(1<<j));
const doily=[];for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)if(!(pairs[i]&pairs[j]))doily.push([i,j]);
console.log([verify(12,K3),verify(40,rook),verify(84,doily)]);
```

In a larger host these constructions still require the exterior-witness guard; none of the degree computations forces that guard in an arbitrary Erdős #600 extremizer.
