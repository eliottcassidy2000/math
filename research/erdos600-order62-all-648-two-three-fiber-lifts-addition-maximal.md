# Every 648-edge binary-palette-order Schläfli extremizer is addition-maximal

On the [order-62 Schläfli page template](https://github.com/eliottcassidy2000/math/blob/8b9d5de7a4a249d0a22009775d317ae6d3b6a298/research/hardy_erdos600_order62_zero_through_four_fiber_ceiling_20261214.md), consider every extremizer with fibers of size two or three and 648 edges, *allowing every maximizing local page mask*. No such graph can be improved by only adding edges, even if added edges leave the old pages or lie inside old fibers. Any improvement starting from one of these graphs must delete at least one old edge as well. This is a scoped obstruction for [Erdős #600](https://www.erdosproblems.com/600), not a bound for unrestricted graphs of order 62.

## The 648 profiles and their masks

There are eight size-three vertices S. The exact size-two/three page ledger is 620+2e(S)−3·triangles(S). The spectral upper bound e(S)≤floor(8·11/6)=14 implies equality at 648 exactly when e(S)=14 and S is triangle-free. The replay finds **3,240** such labeled S. Thus the only pages to consider are 222, 223, and 233.

* 222 is complete and all edges are already in two triangles.
* In 223 every maximizing mask has the full 2×2 board. To reach 14, a board of at most two edges cannot support enough link edges. A three-edge board would require two degree-four link vertices, saturating the board and leaving nothing for the third. With the full board, the link degrees must be (4,3,3): (4,4,2) would use at least nine triangles on a board of capacity eight. The two degree-three links use disjoint halves of the board, so they use opposite rows or opposite columns. In particular the base board is saturated, and each large-side vertex reaches both small fibers, one of them in full.
* In 233 the 3×3 board must be a 6-cycle, and the edges to the size-two part are complete. A board of at most five edges is too small for score 18. At seven edges neither link can have degree six; at eight or nine edges a 2×3 or 3×2 link necessarily has degree three at one of its vertices, so neither link can have degree five. This leaves only six board edges with both degree-six links. Every edge is saturated.

A saturated edge means an old edge already in two triangles. Adding an edge that closes a triangle on a saturated edge is forbidden under *any* pure addition, no matter what other edges are added.

## Cross-page certificate

For each old nonedge ij, inspect the five common old neighbor fibers. If at least one endpoint is a size-two fiber, choose a common neighbor k of size two. The two-size part of its incidence with that endpoint is complete and saturated; the other endpoint reaches at least one vertex of k. If both endpoints are size-three fibers, either choose a common size-three k (each endpoint reaches two of its three vertices in 233), or a common size-two k for which at least one incident page is 233. In both cases every actual choice of endpoints produces a triangle on a saturated edge.

The replay verifies those choices exist in every profile, for all 216 old nonedges per profile. For zero, one, or two large endpoints, respectively, the minimum numbers of sufficient old neighbor fibers are 3, 2, and 3. The check depends only on fiber sizes, not on choosing a convenient page optimizer.

## Page holes and within-fiber edges

In 233 every missing opposite-board edge sees the two size-two vertices through saturated edges. In 223, a missing edge joins a degree-three large vertex to the omitted small vertex on its restricted side; it closes a triangle through the full saturated 2×2 base board. Within a size-two fiber, any old page through it provides a common saturated neighbor. Within a size-three fiber each of its five old pages has a size-two side adjacent to the whole fiber, so any pair in the fiber has at least ten existing common neighbors and itself cannot be added. Thus all missing-edge types are covered.

```js
const schlafli=function schlafli(){
 const pairs=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pairs.push([i,j]);
 function edge(i,j){if(i>j)[i,j]=[j,i];if(j<12)return i<6&&j>=6&&i!==j-6;
  if(i<12)return pairs[j-12].includes(i%6);
  return pairs[i-12].every(x=>!pairs[j-12].includes(x));
 }
 const tri=[];for(let i=0;i<27;i++)for(let j=i+1;j<27;j++)if(edge(i,j))for(let k=j+1;k<27;k++)if(edge(i,k)&&edge(j,k))tri.push([i,j,k]);
 return {tri,edge};
};


const {tri,edge}=schlafli(), N=27,adj=Array(N).fill(0),P=Array.from({length:N},()=>new Int8Array(N));
for(let [i,j,k] of tri){adj[i]|=(1<<j)|(1<<k);adj[j]|=(1<<i)|(1<<k);adj[k]|=(1<<i)|(1<<j);P[i][j]=P[j][i]=k;P[i][k]=P[k][i]=j;P[j][k]=P[k][j]=i;}
function pc(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0xf0f0f0f)*0x1010101)>>>24;}
let winners=0,partial=0,satfail=[],counts=[0,0,0], min=[99,99,99];
function test(S,E){
 if(E!==14)return;
 winners++;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(!(adj[i]>>j&1)){
  const h=(S>>i&1)+(S>>j&1), com=adj[i]&adj[j];
  let v=0;
  if(h<2)v=pc(com&~S);
  else for(let w=com;w;w&=w-1){const k=31-Math.clz32(w&-w);v+=((S>>k&1)||(S>>P[i][k]&1)||(S>>P[j][k]&1))?1:0;}
  counts[h]++;min[h]=Math.min(min[h],v);if(!v)satfail.push([S,i,j,h]);
 }
}
function dfs(i,S,k,E){
 if(!k){test(S,E);return;}
 for(let j=i;j+k<=N;j++){let f=S&adj[j];if(E+pc(f)>14)continue;
  let T=false;for(let w=f;w;w&=w-1){let p=31-Math.clz32(w&-w);if(adj[p]&f){T=true;break;}}
  if(!T)dfs(j+1,S|1<<j,k-1,E+pc(f));
 }
}
dfs(0,0,8,0);
if(winners!==3240 || satfail.length || min.join()!=="3,2,3")throw Error("cross-pair certificate");
console.log({winners,counts,min});
```
