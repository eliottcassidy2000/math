# Eight-vertex covers exclude all seven-tetrahedron norm-120 charts

If a Moore-57 graph has an integral −8 word of squared norm 120, each cubic deficiency shore has at most **five K₄ components**, and the number of ambient vertices missing the support satisfies **252≤n₀≤280**. This uses [Euler's quotient census](https://github.com/eliottcassidy2000/math/blob/1695c809491c117fa7cef1654cb2bb1167460856/research/moore57-norm120-six-impossible-seven-size-trichotomy.md), which rules out six but leaves three integral component quotients at seven. The new exclusion is *inside* the rectangular binary blocks, not a further restriction on their sums alone.

## A K₄ contact colors a target component by a covering

Keep the binary cross-incidence matrix W, whose two cubic deficiency graphs satisfy RW=WS. When a K₄ source component touches a target component B, the quotient column sum of its block is 1 (never two, by pair deficiency). The rows then color all vertices of B by their one K₄ neighbor, with four equal color classes. Since R acts on the four source vertices as J₄−I, the equation RW=WS says that each target vertex has one neighbor of each other color and none of its own color. In particular this is a graph covering B→K₄, not an arbitrary balanced coloring.

Two distinct K₄ source components touching B give two such coverings. Their fibers must be pairwise orthogonal in the weak sense that any fiber of the first intersects any fiber of the second in **at most one** vertex: a larger intersection would give the corresponding pair of source points two common support neighbors, forbidden by Moore girth five.

## An eight-vertex component cannot host two such readings

If B has eight vertices and covers K₄, it is a connected two-lift of K₄. In any covering its four fibers are pairs at distance at least three (adjacent vertices have different colors and any two neighbors of one vertex have different colors). Consider the graph on the eight vertices joining those at distance at least three. Its permitted perfect matchings overcount the fiber partitions, which suffices: any two such matchings share an edge.

One way to see this is the following finite certificate. Label the two sheets separately over each vertex. For each of the six base edges its two lifted edges are either parallel or crossed, giving exactly 64 labeled masks, of which 56 are connected. Eight connected masks yield one permitted matching; forty-eight yield two, and in each case the pair share edges. The replay enumerates all perfect matchings of the distance-≥3 graph directly and checks pairwise intersection, without relying on the count alone.

```js
const E=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)E.push([i,j]);
function matched(a,ok){
 if(!a.length)return [[]];
 const [i,...J]=a;return J.flatMap((j,k)=>ok[i][j]?matched(J.slice(0,k).concat(J.slice(k+1)),ok).map(S=>[[i,j],...S]):[]);
}
let hist={};
for(let mask=0;mask<64;mask++){
 const A=Array.from({length:8},()=>[]);
 for(let r=0;r<6;r++){const[i,j]=E[r];for(let t=0;t<2;t++){let u=2*i+t,v=2*j+(t^(mask>>r&1));A[u].push(v);A[v].push(u);}}
 const seen=new Set([0]);for(const u of seen)for(const v of A[u])seen.add(v);
 if(seen.size<8)continue;
 const ok=A.map((n,i)=>A.map((m,j)=>j!==i&&!n.includes(j)&&!n.some(u=>m.includes(u))));
 const L=matched(Array.from({length:8},(_,i)=>i),ok), n=L.length;
 for(const P of L)for(const Q of L)if(!P.some(([x,y])=>Q.some(([u,v])=>x===u&&y===v)))throw Error('orthogonal pair');
 let tri=0;for(let u=0;u<8;u++)for(const v of A[u])for(const w of A[v])if(A[w].includes(u))tri++;
 hist[tri/6+","+n]=(hist[tri/6+","+n]??0)+1;
}
if(hist["4,2"]!==48 || hist["0,1"]!==8 || Object.keys(hist).length!==2)
 throw Error("cover check");
```

Any shared edge is an entire common two-element fiber, violating weak orthogonality. Therefore **each size-eight target component can touch at most one source K₄ component**.

## Apply to the three surviving quotient signatures

When one shore has seven K₄ components the other shore, by Euler's census, has respectively (c,r)=(7,4), (3,6), or (1,7), where c counts K₄ and r counts size-eight components. There are no other target sizes in those three cases. A single source K₄ row needs weighted size 32 across its used components: a target K₄ used contributes 4 and a target size eight contributes 8, as seen from a_i k_ij=b_j l_ij with l_ij=1 and total row sum 8. So each source row needs at least ceil((8−c)/2) size-eight components. The seven rows therefore require at least 7, 21, or 28 contacts with size-eight components. They can have at most r=4,6,7, respectively. All three fail.

With six already excluded, at most five K₄ components remain on either shore. The [outside-vertex clique ledger](https://github.com/eliottcassidy2000/math/blob/dc2106ed34a73aa8d224795cb9227c8668204104/research/moore57-norm120-cubic-deficiency-clique-ledger.md) gives n₄≤5, 3n₃+4n₄≤60 and n₀=280−n₃−3n₄. Maximizing the loss over integer n₄≤5 gives n₃+3n₄≤28 and hence n₀≥252.

**Archive transfers.** The [8–9 square-sum orbit lift](https://github.com/eliottcassidy2000/math/commit/5c7c02f80604e60d0145f623c6cc757cc2cddd8a) keeps the two sheets and endpoint assignments rather than just the orbit length; the two-lift certificate needs precisely that marking. The [CRT quartic trace](https://github.com/eliottcassidy2000/math/commit/b4eabcb81636b4a3ef35f1556ec076a2a61be1b1) bounds the intersection of two readings rather than trusting their individual admissibility; here individually valid colorings collide in an entire shared fiber. The [marked Tate comparison pair](https://github.com/eliottcassidy2000/math/commit/861a3a86098bfba6b85fedb22d0408bcf4baff2e) uses the same integral object to separate local reads: here both coverings must live on the same eight-vertex component, not two separately isomorphic copies.
