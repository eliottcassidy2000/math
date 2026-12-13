# Erdős #600: a bounded witness palette gives a sublinear matching bound

**Proved local constraint, not a solution of #600.** Start from [Cauchy's compression of distinct fixed-size witness sets](https://github.com/eliottcassidy2000/abstract-structures/blob/42c7534bfbcae4117181c10b8dfbfa23819c342a/abstract-concepts/erdos600-three-page-sunflower-witness-kernel.md) and the [repeated-witness link repair](https://github.com/eliottcassidy2000/math/blob/cd4f99d7aeed256a2f4a1d4ca06571e57ca5b9f3/research/hardy_erdos600_repeated_witness_link_repair_20261213.md). The repeated-witness argument only needs a small *union* of witness marks for the endpoints being switched, not a per-endpoint codegree bound. Applying that switch to every tip link yields an edge budget; combining it with induced-matching conflicts yields the following.

Let every edge of G lie in exactly one triangle; let n=|V(G)|, and let g=F₂(n)−e(G), where F₂(n) is the maximum number of edges in an n-vertex graph with every edge in one or two triangles. Fix a vertex x and a palette W⊂N(x). On the nonneighbors y≠x for which N(x)∩N(y)⊂W (inclusion here permits equality), take the induced graph H. Write s=floor((g+3|W|)/2). Then either s=0 and H has no edges, or:

- e(H) ≤ ns.
- Every matching of m edges in H satisfies
```
m² + s m ≤ 2ns².
```
  In particular H has a vertex cover of size at most 2s√(2n) and an independent set obtained by removing at most that many vertices. For bounded palette size and gap, the cover is O(√n), regardless of how often the same witness set occurs.

## The switch

For any induced subgraph H[Q] with all degrees 1 or 2, delete the complete original triangles containing xw for w∈W, with loss at most 3|W| edges. No deleted edge belongs to a triangle different from its own, and no deleted edge joins two vertices in Q. Then add xq for all q∈Q. No surviving old x-neighbor belongs to N(q); the pages of xq are exactly its neighbors in H[Q]. Each surviving old Q-edge gets one extra page and no other old edge does. Thus |Q|≤g+3|W|. An induced matching therefore has at most s edges.

## Two counts on the endpoints of a matching

For any vertex w the graph on N(w) is a perfect matching (if N(w) is empty, an empty matching). In particular, all edges in H supported by w form an **induced** matching in H and their load is ≤s. Summing over all tips gives e(H)≤ns.

For a specified matching of size m, let Q be its 2m endpoints and E=e(H[Q]). The graph on its m matched pairs, with adjacency meaning at least one cross edge between the two pairs, has independence number at most s. Turán's theorem on the complement gives at least m(m−s)/(2s) conflict edges. Every conflict costs a different physical edge outside the original matching. Consequently E≥m/2+m²/(2s).

Since E≤ns, the displayed quadratic follows. If H[Q] is triangle-free then its tips all lie outside Q and E≤(n−2m)s, improving the left side to m²+5sm. The endpoints of a maximal matching form a vertex cover; take a maximum matching to obtain the size bound.

**Remaining barrier.** This controls edges *between* endpoints of bounded witness palette, not the number of endpoint vertices or high-codegree partners outside that palette. A large independent repeated class can still exist. The [borrowed-witness cut route](https://github.com/eliottcassidy2000/math/blob/dd2be4715d26f2cc7b357b79af02f2fc7c66758e/research/erdos600_borrowed_witness_conflicts_half_spoke_cut_20261213.md) is a separate attempt to switch across that boundary.

## Replay

```js
function replay(){
 let palettes=0, matchings=0, maxcheck=0;
 const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
 for(let n=1;n<=6;n++){
  const V=Array.from({length:n},(_,i)=>i), E=V.flatMap(i=>V.slice(i+1).map(j=>[i,j]));
  const adj=m=>{let A=V.map(()=>0);E.forEach(([i,j],k)=>{if((m>>k)&1){A[i]|=1<<j;A[j]|=1<<i;}});return A;};
  const p=(A,i,j)=>pc(A[i]&A[j]), has=(A,i,j)=>!!((A[i]>>j)&1);
  let F=0,G=[];
  for(let m=0;m<1<<E.length;m++){let A=adj(m), S=E.filter(([i,j])=>has(A,i,j)).map(([i,j])=>p(A,i,j));if(S.every(s=>s>=1&&s<=2))F=Math.max(F,S.length);if(S.every(s=>s===1))G.push([A,S.length]);}
  for(const [A,e] of G)for(const x of V)for(let W=A[x];;W=(W-1)&A[x]){
   const U=V.filter(y=>y!==x&&!has(A,x,y)&&!(A[x]&A[y]&~W)), H=E.filter(([i,j])=>U.includes(i)&&U.includes(j)&&has(A,i,j));
   const s=Math.floor((F-e+3*pc(W))/2);
   for(const w of V)if(H.filter(([i,j])=>has(A,w,i)&&has(A,w,j)).length>s)throw Error("tip load");
   const visit=(i,Q,m)=>{
    if(i===H.length){
     const S=H.filter(([u,v])=>(Q>>u&1)&&(Q>>v&1)), c=S.length;
     if(m&&(!s||m*m+m*s>2*s*c||c>s*n || (!S.some(([u,v])=>A[u]&A[v]&Q)&&c>s*(n-2*m))))throw Error("matching count");
     if(Q&&U.filter(y=>Q>>y&1).every(y=>pc(A[y]&Q)<=2)){
      const B=A.slice();
      for(const w of V)if(W>>w&1){B[x]&=~(1<<w);B[w]&=~(1<<x);}
      let R=B.slice();
      for(const [j,k] of E)if(has(B,j,k)&&!p(B,j,k)){R[j]&=~(1<<k);R[k]&=~(1<<j);}
      for(const y of V)if(Q>>y&1){R[x]|=1<<y;R[y]|=1<<x;}
      if(E.some(([j,k])=>has(R,j,k)&&(p(R,j,k)<1||p(R,j,k)>2)))throw Error("repair");
      maxcheck++;
     }
     matchings++; return;
    }
    visit(i+1,Q,m);
    const [u,v]=H[i], b=(1<<u)|(1<<v);
    if(!(b&Q))visit(i+1,Q|b,m+1);
   };
   visit(0,0,0);palettes++;
   if(!W)break;
  }
 }
 return [palettes,matchings,maxcheck];
}
if(replay().join()!=="4215,7017,2442")throw Error("case count");
```
