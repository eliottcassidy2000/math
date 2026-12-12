# The indexed-invisible metagraph cube has no shortcuts, even geodesic ties

The [path-block-invisible strong tournament family](https://github.com/eliottcassidy2000/math/commit/63f5fecd30a181a40c35a443b2243ec44906d2ef) on 5k+2 vertices is not only an induced cube. It is **isometric and geodesically convex** in the complete arc-flip metagraph of tournament isomorphism classes. Thus two cube words differing in h positions have distance h, and every shortest path flips precisely those modules in some order. The statement is stronger than an induced cube and does not assume intermediate tournaments have the common score or path-block readings.

## Price every relocation

Use the established five-vertex seeds A and B (nonisomorphic, one flip apart, both with sorted scores 1,1,2,3,3). Put one seed in each of k ordered slots, with later slots beating earlier ones. Wrap the core S by S→u→v→S. At slot j, counted from zero, scores range over [2+5j,4+5j]; wrappers u,v have scores 1,5k.

Distance between unlabeled tournaments is the minimum number of disagreeing arcs over all vertex bijections. In one direction an optimal bijection gives a sequence of flips. In the other, choose labels along any metagraph path by carrying the labeling across each flipped arc; the endpoint labeling has no more disagreements than steps.

Fix any vertex bijection between two members of the cube. Call a vertex moved if it changes slots, counting each wrapper as its own slot. Let m be the number of moved core vertices and b the number of core slots that contain at least one of them. Every core-to-core relocation changes score by at least 3. A relocation from core to wrapper changes score by at least 1; each such relocation also forces the source vertex of that wrapper to move, changing its score by at least 1. Therefore the sum of absolute score changes over the moved vertices is at least 2m. Each disagreeing arc incident to moved vertices pays at most two units toward that sum, so at least m disagreeing arcs touch moved vertices.

A slot with no moved vertices is mapped bijectively to itself. Whenever its bit differs between the two cube words, some internal arc disagrees since A and B are nonisomorphic. These arcs do not touch moved vertices and were not already counted. At most b of the h bit changes are in damaged slots, so total disagreements are at least m+h−b≥h. One fixed flip in each of the h changed slots attains h.

## Equality cannot move a slot

For k=1 convexity is immediate. For k≥2 a core-to-core relocation would make the moved-vertex degree sum strictly exceed 2m, so cannot occur at equality. An equality bijection with m>0 must instead send one or both moved core vertices to wrappers, each with score change exactly 1. It must move just those source wrappers and no others, also with change exactly 1; any extra degree cost gives strict inequality.

* If only one wrapper moves, its other wrapper is fixed. When a core vertex maps to u, it loses to the source v but its image u beats the target v. When a core vertex maps to v, it beats the source u but its image v loses to the target u. Either way a disagreeing arc has only one moved endpoint.
* If both move, the source vertex sent to u has score 2 and belongs to the bottom slot. The source vertex sent to v has score 5k−1 and belongs to the top slot. The score-two vertex wins one arc inside its slot (and one against u); its internal outneighbor is not moved, since the other core vertex moved is in a distinct slot. The image u loses to the image of that outneighbor, so again a disagreeing arc has just one moved endpoint.

A disagreeing arc with only one moved endpoint pays at most one unit toward the moved score sum. Thus strictly more than m disagreeing arcs touch moved vertices, ruling out equality. If m=0, then moving the wrappers would also force at least one disagreeing arc incident to them, without changing the required h internal disagreements. So any optimal bijection preserves all slots and both wrappers. Along a shortest path no arc can be flipped twice and each differing slot must use its one flip. All intermediate classes stay in the same cube.

The distance theorem concerns the ordinary arc-flip metric. It does not assert that a chosen deck invariant agrees on arbitrary families, nor that a shortest path in a different trade metric must stay in the cube.

## Exact replay

Exhaustive relabeling search with necessary score and disagreement bounds rejected shortcuts for all 155 endpoint pairs through k=4. It independently rejected slot-crossing geodesic ties for the 154 pairs with 2≤k≤4.

```js
function board(k,w){
 const n=5*k+2,u=n-2,v=n-1;
 const edge=(i,j)=>{if(i===u)return j===v;if(i===v)return j<u;if(j===u)return true;if(j===v)return false;
 const a=Math.floor(i/5),b=Math.floor(j/5);
 if(a!==b)return a>b;
 const l=i%5,r=j%5,swap=(Math.min(l,r)===0&&(Math.max(l,r)===4||(Math.max(l,r)===2&&(w>>a&1))));
 return swap?l<r:l>r;};
 return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i!==j&&edge(i,j))));
}
function cheaper(A,B,budget,requireCross=false){
 if(budget<0)return false;
 const n=A.length,score=G=>G.map(r=>r.reduce((a,b)=>a+b,0));
 const a=score(A),b=score(B),P=[],members=Array(n).fill(false);
 const slot=i=>i<n-2?Math.floor(i/5):i;
 function rec(h,s){
   if(P.length===n)return !requireCross||P.some((j,i)=>slot(i)!==slot(j));
   const i=P.length;
   for(let j=0;j<n;j++)if(!members[j]){
     const t=s+Math.abs(a[i]-b[j]);if(t>2*budget)continue;
     let e=h;for(let l=0;l<i&&e<=budget;l++)e+=A[i][l]!==B[j][P[l]];
     if(e>budget)continue;
     members[j]=true;P.push(j);if(rec(e,t))return true;P.pop();members[j]=false;
   }
   return false;
 }
 return rec(0,0);
}
```
