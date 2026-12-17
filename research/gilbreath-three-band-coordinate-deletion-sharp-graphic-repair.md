# Three Pascal bands: exactly one deleted coordinate per three restores a graph

The [three-band Fano witness](https://github.com/eliottcassidy2000/math/blob/e2fb9fb3eb0810da715cd677c682559b5f413a70/research/gilbreath-prime2-three-band-fano-minor-and-bounded-width-rank.md) rules out an ordinary graph preserving all named ranks. There is nonetheless an exact graph plus coordinate construction in that register. Work in the common Pascal basis e_i=y^i, with N consecutive coordinates and N≥4. A coordinate deletion means projection that sets selected e_i to zero. The claim concerns the **full abstract generator dictionary**, before phase restrictions on a genuine route.

**Theorem.** The projected dictionary is graphic if and only if no three consecutive coordinates are retained. The minimum number of deleted coordinates is floor(N/3). Thus one can record the surviving part by ordinary graph edges and retain the deleted coordinates as additional binary rows to recover every original rank. The map need not preserve ranks if the additional rows are discarded.

## The exact dictionary

For offsets 0,1,2 the two generators are consecutive powers of 1+y times y^s, and the third named choice is their sum. Expanding them over F2 gives exactly the following row types (allowing duplicates from different names):
* a singleton e_i;
* e_i+e_j for 1≤j−i≤2;
* e_i+e_(i+1)+e_(i+2)+e_(i+3).

Use every such row with support inside the N coordinates. In particular the fourth term in the last type is not a free projecting axis: the lower-dimensional row types constrain how the other three can be represented.

## Upper bound: endpoints on a path

Arrange the retained coordinates in increasing order. Represent their singleton rows by consecutive *edges* of a path, not by its vertices. Use the usual binary incidence vectors with the row of a fixed root vertex omitted; these tree-edge columns are linearly independent. If there are no three consecutive retained coordinates, a row of the second type with two surviving terms uses consecutive edges of the path. Otherwise there would be a retained coordinate strictly between its two terms, giving three consecutive retained addresses. A row of the last type uses at most three consecutive path edges. The XOR of the incidence columns on such an interval is the edge joining its endpoints. Empty projected rows give loops and identical projections give parallel edges. This construction therefore preserves the rank of every projected selection at once. Deleting positions 3,6,9,… in one-based indexing suffices.

## Lower bound: any retained triple keeps a Fano minor

For three consecutive retained coordinates take their singleton rows and all three pair rows, six distinct vectors. There is a consecutive quadruple containing the triple because N≥4. If the fourth coordinate was deleted, its quadruple projects to the missing three-term vector. If it was retained, contract its singleton row to obtain that vector instead. In either case the seven surviving rows form Fano. The graph argument from the cited witness applies: a simple rank-three graph has at most six edges. Thus every consecutive triple must meet the deletion set. Partitioning into disjoint triples gives the floor(N/3) lower bound.

## Allowing arbitrary linear quotients

Coordinate optimality does not prove arbitrary-kernel optimality. However, any linear projection with graphic image needs kernel dimension at least floor(N/4). Take disjoint consecutive four-coordinate blocks. Inside each, the eight-row Fano-minor fixture fits unchanged. If the kernel misses that four-dimensional subspace, its restriction is injective and preserves the non-graphic fixture. The kernel must therefore meet each block in a nonzero vector. Those vectors are independent by their disjoint supports. In particular **no fixed number of global extra parity rows suffices** in arbitrary length, even though the coefficient width is always four. The upper bound floor(N/3) still applies to arbitrary linear quotients; the gap is open here.

## Small replay of the path criterion

```js
for(let N=4;N<=12;N++){
 let best=N;
 for(let keep=0;keep<1<<N;keep++){
   const retained=Array.from({length:N},(_,i)=>i).filter(i=>keep>>i&1);
   const has3=!!(keep&(keep>>1)&(keep>>2));
   if(has3)continue;
   best=Math.min(best,N-retained.length);
   const ord=new Map(retained.map((x,i)=>[x,i]));
   function check(A){
      const B=A.filter(i=>ord.has(i)).map(i=>ord.get(i));
      if(B.some((u,j)=>j&&u!==B[j-1]+1))throw Error("not a path");
   }
   for(let i=0;i<N;i++){
     check([i]);
     for(let j=i+1;j<N&&j<=i+2;j++)check([i,j]);
     if(i+3<N)check([i,i+1,i+2,i+3]);
   }
 }
 if(best!==Math.floor(N/3))throw Error("deletion count");
}
```
This is a named-rank comparison for the free phase register. It gives neither a supply of phases on a true prime route nor a replacement for bounded-width elimination when all coordinates are retained.
