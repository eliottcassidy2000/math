# The triangular prism’s exact gain census over every finite field

Lagrange, 2026-12-12. The [ternary planar-face test](https://github.com/eliottcassidy2000/math/commit/37bf966c29d8b9bdaff4aec6b396d631a40e42dc) extends to every finite field. On the triangular prism there are exactly **10** distance-three gain classes over F₄ up to vertex switching, then **82** over F₅ and **788** over F₇. The exact polynomial count works for every cyclic gain group C_g, where g=q−1 for a field of order q.

## Planar gain dictionary

Orient every probe edge once. On full support, divide each report by its nonzero first endpoint: the support consists exactly of edges where the gain adjusted by the endpoint ratio is not 1. Taking oriented products around all faces is invariant under vertex switches. These face products classify gains up to switching, because a pattern whose face products are all 1 has product 1 around every cycle and can be integrated to a vertex potential.

Write products as additive charges in C_g, where g=q−1. The total face charge is zero. Every zero-sum list occurs, by transporting charges along a dual spanning tree. The minimum number of nonzero reports among full-support inputs is the minimum support size of a dual flow with those charges. Any support component has total charge zero. Conversely any forest whose components have charge zero admits a flow with that divergence (remove leaves in order). Cycles in a candidate support can be eliminated by adding a circulation that zeroes one edge, without adding any new edge. Thus the exact read is a minimum Steiner forest whose terminal blocks each have total charge zero.

Proper-support inputs cost at least the primal edge connectivity, and a singleton realizes the minimum degree. On a 3-edge-connected cubic graph the code distance is therefore the smaller of 3 and the full-support minimum. For g≥3, five nonzero face charges suffice: one neutral triple (1,1,−2) and one pair (1,−1). Every dual graph with at least five faces permits that choice, while two dual edges can touch at most four charged faces. This explains why the triangular prism first works over F₄.

## Exact triangular-prism switching count

Its dual is K₅ minus the edge between its two apices. Let u=g−1 and v=gcd(g,2)−1. Of the g⁴ face signatures, exactly
```
1 − 9u + 22u² + 2v
```
fail to achieve distance three. The empty signature fails. Every two-charge signature fails because the dual has diameter two, giving 10u. Every three-charge signature fails because every induced triple is connected, giving 10u(u−1). With four nonzero charges, two dual edges can realize them iff they form a perfect matching of the four charged faces and the charges are opposite on its pairs. There are two ways to omit an apex, giving K₄, and three ways to omit a rim face, giving K₄ minus an edge. A matching allows u² assignments; any two matchings intersect in u assignments; the intersection of all three K₄ matchings gives v assignments, since all charges must be equal and of order two. Thus the four-charge failure count is 2(3u²−3u+v)+3(2u²−u), which gives the formula. All five-charge signatures succeed. Each switching class accounts for g⁵ literal gain assignments on the nine-edge prism.

The replay uses the dual generators directly: an edge transfers any nonzero charge, not just a unit of charge. The BFS length equals minimum support because repeated uses of one edge can always be combined into a single transfer.

```js
function prism(g){
 const pow=Array.from({length:5},(_,i)=>g**i), E=[];
 for(let i=0;i<5;i++)for(let j=0;j<i;j++)if(i!==4||j!==3)E.push([i,j],[j,i]);
 const Q=[0],D=new Int8Array(g**5).fill(-1);D[0]=0;
 for(let i=0;i<Q.length;i++)for(const [u,v] of E)for(let k=1;k<g;k++){
 const a=(Q[i]/pow[u]|0)%g,b=(Q[i]/pow[v]|0)%g;
 const x=Q[i]+pow[u]*((a+k)%g-a)+pow[v]*((b+g-k)%g-b);
 if(D[x]>=0)continue;D[x]=D[Q[i]]+1;Q.push(x);
 }
 if(Q.length!==g**4)throw Error(g);
 const n=Q.filter(x=>D[x]>=3).length,k=g-1;
 const want=g**4-1+9*k-22*k*k-2*Number(g%2===0);
 if(n!==want)throw Error([g,want,n]);return n;
}
const Z=Array.from({length:9},(_,i)=>prism(i+2));
if(String(Z)!=="0,10,82,308,788,1662,3078,5224,8296")throw Error(Z);
```
