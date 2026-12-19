# Two weight levels give every arity of incompatible Frobenius lifts

This sharpens the [Hamming-star construction](https://github.com/eliottcassidy2000/math/commit/1cc2a2cf7c508ae80404b1f845d271969d8e52c1) and extends the [five-coordinate triple](https://github.com/eliottcassidy2000/math/commit/9e35239fee422316603b6c6b95cfa0f1a7f11efc). We keep the same full split congruence order for every subfamily, with two nonempty blocks at each marked prime and with these partitions distinct.

**Exact criterion.** Let S⊆{0,1}^m be the realized membership patterns in the two blocks of each of m primes. A simultaneous commuting choice for the primes indexed by I exists iff S contains v and v⊕e_i for every i∈I.

Indeed, the two chosen representatives of an i-selector must have equal j-bits for every j≠i. Otherwise they would split some j-block, because the distinct two-block j-partition cannot refine the i-partition. Hence an i-selector is an edge in direction i, with actual representatives attached to its endpoints. For i≠j each composition is constant (the output of each selector lies in one block of the other); the two constants agree exactly when the chosen edges share an actual endpoint. Pairwise-intersecting edges of a hypercube share a vertex, since the hypercube has no triangle. Conversely, from such a star choose the same actual coordinate representing its center for all edges. Duplicate membership patterns do not improve minimum size.

**Compressed construction for every m≥3.** Keep exactly the words of weights one and two. At e_i the found directions are *all except i*, so deleting the i-th marked prime is sufficient, while the full m-family is not. A weight-two word has only the two downward neighbors, hence it cannot accidentally support every direction. The number of coordinates is exactly m(m+1)/2, with no separation or coding-distance hypothesis. Explicit selectors: given the missing prime i, for each j≠i choose e_i as the bit-zero representative and e_i+e_j as the bit-one representative. They preserve every partition of the original order and compose to the constant e_i.

**Exact minimum for m=3,4,5,6 in this two-block model:** 5, 10, 13, 21 coordinates. The search below is exhaustive up to the elementary translation that normalizes the center missing direction 0 to the zero word. For each missing direction it retains the center and every required neighbor, and marks the single missing neighbor forbidden. Every valid witness contains the union of some such partial stars, and deleting everything outside that union cannot create a forbidden full star. Thus it suffices to minimize that union. Both partitions are nonempty and distinct in these examples: the existence of an edge in each direction already implies both assertions. The numerics refer to two-block partitions only.

```js
for(const [m,want] of [[3,5],[4,10],[5,13],[6,21]]){
 const n=1<<m,b=Array.from({length:n},(_,j)=>1n<<BigInt(j));
 const bank=Array.from({length:n},(_,v)=>Array.from({length:m},(_,i)=>{
   let s=b[v];for(let j=0;j<m;j++)if(i!==j)s|=b[v^(1<<j)];return s;
 }));
 const full=bank.map((r,v)=>r[0]|b[v^1]);
 let best=m*(m+1)/2+1;
 function pc(x){let k=0;while(x){k++;x&=x-1n;}return k;}
 function dfs(i,on,off){
  const k=pc(on);if(k>=best)return;
  if(i===m){best=k;return;}
  const menu=[];
  for(let v=0;v<n;v++){
   const x=on|bank[v][i], y=off|b[v^(1<<i)];
   if((x&y)||full.some(z=>(z&x)===z))continue;
   const u=pc(x);if(u<best)menu.push([u,x,y]);
  }
  menu.sort((a,b)=>a[0]-b[0]);
  for(const [u,x,y] of menu)if(u<best)dfs(i+1,x,y);
 }
 dfs(1,bank[0][0],b[1]);if(best!==want)throw Error([m,best]);
}
```

The two weight levels make the obstruction a shared-register problem, not an issue with finding a local map. This does not infer a Frobenius obstruction outside split congruence orders.
