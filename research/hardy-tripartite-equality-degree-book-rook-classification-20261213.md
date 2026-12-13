# Tripartite equality in the degree–book ledger is a rook-complement blow-up

Start from [Shannon's three-slack atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/d16e651bd3317f99360be6a90af0348e9e04c49e/abstract-concepts/degree-book-linear-ledger-and-three-slacks.md). Its [exact degree–book inequality](https://github.com/eliottcassidy2000/math/blob/2701a707a60f5aad7e5f920db5e10c69f73fa9d0/research/erdos-1033-600-linear-degree-book-ledger.md) states that above Mantel, S+3b ≥ 12m/n−n, with equality exactly when the graph is regular, every edge has b pages, and no outside vertex sees zero or three corners of a triangle.

**Classification in the tripartite case.** Under those structural conditions with b>0, a tripartite graph is either balanced complete tripartite or an equal-cell blow-up of the complement of a 3×t rook graph (t≥3). For strict above-Mantel equality, the rook possibility requires t≥5. This does not classify nontripartite equality or improve the constant on the low-S side.

## Look at missing cross edges

Fix the three color classes A, B, C, and let H consist precisely of missing edges *between* distinct classes of G. An edge of G lies in a triangle. If a vertex in color A misses y in B and z in C, then y,z must miss one another: otherwise a triangle containing yz has its remaining vertex in A, and all its corners miss the original vertex, a contradiction. So two H-edges through a vertex whose other endpoints have different colors force the third H-edge.

It follows that every H-component meeting all three colors is complete tripartite on its own color classes. It contains a triangle to start: traverse a path from a two-color H-edge to the first vertex of the third color and close a mixed two-step. Grow from that triangle. A new vertex joining a built vertex of a second color joins it to every built vertex of the third color by closure. Using any such third-color vertex then joins the new vertex to every built vertex of the second color. Continue along a spanning search. This is an exact color-marked closure rule, not a statement about the ordinary complement.

Let n_i be the three color sizes, and d the common degree in G. The H-degree of a vertex of color i is h_i=n−d−n_i. Every rainbow H-component has cell sizes x_i determined by x_j+x_k=h_i, independent of the component. In particular x_i−x_j=n_i−n_j.

## A rainbow component forces the whole chart

Suppose there is a rainbow H-component. If there are two, compare an edge of G between their cells in colors i and j. Its pages in color k are exactly n_k−2x_k, so n_k=b+2x_k for every k. Combining this with x_i−x_j=n_i−n_j forces equal x_i and equal n_i. Any vertex outside these rainbow components, by comparing it to cells in the other two colors of a rainbow component, must miss x_k>0 vertices of each other color. Its H-component would be rainbow too. Thus all cells are equal and G is the claimed rook complement; b>0 gives t≥3.

If there is exactly one rainbow component and an outside vertex, comparing the outside vertex to its other two rainbow colors gives missing counts n_k−b−x_k in each of the other two colors. These counts are equal, since n_k−x_k is independent of k. An outside component uses at most two colors, so both counts are zero. That vertex has H-degree zero, contradicting the degree of its same-color vertex in the rainbow component. If no outside vertices exist, the whole graph G is edgeless, excluded. So exactly one rainbow component is impossible.

## Otherwise the chart is complete

For any triangle, the number of outside vertices seeing two corners is 3(b−1), by counting its edges' additional pages. Every other outside vertex sees one. The common triangle degree sum then gives 3d=n+3b. Suppose H has an edge between A and B. Every z in C is adjacent in G to either endpoint, since their H-component is not rainbow. The edges from z to these endpoints have b pages, in B and A respectively. It follows that z's H-neighbor counts in both A and B equal
```
|B|−b−h_A = |A|−b−h_B = n/3−|C|.
```
They cannot both be positive, so each is zero and |C|=n/3. The vertices of C then have H-degree zero, giving d=2n/3 and h_A+h_B=0, contradicting the H-edge. Hence H is empty, and regularity balances the three parts.

Conversely, both families have the three equality marks. For an equal-cell rook blow-up of cell size s, n=3ts and d=2(t−1)s, so d>n/2 iff t≥5. This classification is for exact double-scale equality in the dense degree/book bound. It neither establishes a stability radius nor solves fixed-cap Erdős #600.

## Replay

The following verifies regular labeled tripartite graphs through order nine in fixed sorted class sizes (3,231 candidate graphs, counting also different marked part sizes); it also checks nine explicitly constructed rook blow-ups. The classification proof is independent of the enumeration.

```js
function replay(){
 let cases=0,hit=[], generated=0;
 const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
 function ok(G){
  const n=G.length,d=pc(G[0]);if(!d||G.some(r=>pc(r)!==d))return false;
  let b=-1;
  for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)if(G[u]>>v&1){
   const C=G[u]&G[v],p=pc(C);
   if(!p||b>=0&&b!==p)return false;b=p;
   for(let w=v+1;w<n;w++)if(C>>w&1)
    if(pc(G[u]|G[v]|G[w])!==n||(G[u]&G[v]&G[w]))return false;
  }
  return b>=1;
 }
 function check(G,col){
  const n=G.length, seen=new Set(), comps=[];
  for(let i=0;i<n;i++)if(!seen.has(i)){
   const Q=[i];seen.add(i);
   for(const a of Q)for(let b=0;b<n;b++)if(col[a]!==col[b]&&!(G[a]>>b&1)&&!seen.has(b)){seen.add(b);Q.push(b);}
   comps.push(Q);
  }
  if(comps.every(q=>q.length===1)){
   if([0,1,2].some(c=>col.filter(k=>k===c).length!==n/3))throw Error("unbalanced complete");
   return 0;
  }
  const s=n/(3*comps.length);
  if(comps.length<3||!Number.isInteger(s)||comps.some(q=>[0,1,2].some(c=>q.filter(k=>col[k]===c).length!==s)))throw Error("components");
  for(const Q of comps)for(const u of Q)for(const v of Q)if(G[u]>>v&1)throw Error("component edge");
  return comps.length;
 }
 for(let n=3;n<=9;n++)for(let a=1;a<=n/3;a++)for(let b=a;b<=(n-a)/2;b++){
  const col=Array.from({length:n},(_,i)=>i<a?0:i<a+b?1:2), E=[];
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(col[i]!==col[j])E.push([i,j]);
  // Prune before completing graphs: nonzero regularity fixes each degree.
  const G=Array(n).fill(0), deg=Array(n).fill(0), rem=col.map(c=>col.filter(k=>k!==c).length);
  for(let d=2;d<=Math.min(...rem);d++){
   if(n*d%2||d<=n/3)continue;
   function visit(k){
    if(k===E.length){cases++;if(ok(G))hit.push([n,a,b,d,check(G,col)]);return;}
    const [i,j]=E[k];rem[i]--;rem[j]--;
    if(deg[i]+rem[i]>=d&&deg[j]+rem[j]>=d)visit(k+1);
    if(deg[i]<d&&deg[j]<d&&deg[i]+rem[i]+1>=d&&deg[j]+rem[j]+1>=d){
     deg[i]++;deg[j]++;G[i]|=1<<j;G[j]|=1<<i;visit(k+1);G[i]^=1<<j;G[j]^=1<<i;deg[i]--;deg[j]--;
    }
    rem[i]++;rem[j]++;
   }visit(0);
  }
 }
 for(let t=3;t<=7;t++)for(let s=1;3*t*s<=30;s++){
  const n=3*t*s,col=Array.from({length:n},(_,i)=>Math.floor(i/(t*s)));
  const G=col.map((r,i)=>col.reduce((a,q,j)=>r!==q&&Math.floor(i/s)%t!==Math.floor(j/s)%t?a|(1<<j):a,0));
  if(!ok(G)||check(G,col)!==t)throw Error("rook example");generated++;
 }
 return {cases,hit:hit.reduce((z,h)=>(z[h.join()]=(z[h.join()]||0)+1,z),{}),generated};
}
const r=replay();
if(r.cases!==3231||r.generated!==9||
 JSON.stringify(r.hit)!==JSON.stringify({"3,1,1,2,0":1,"6,2,2,4,0":1,"9,3,3,4,3":36,"9,3,3,6,0":1}))throw Error("census");
```
