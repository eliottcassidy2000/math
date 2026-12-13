# Pair comparisons cut the sparse-contact read cost further

Combine [the exact sparse point bank](https://github.com/eliottcassidy2000/math/commit/58a36187ba9c6778c7709eb19aeb8bc85af47625) with [Hardy's marked wall comparisons](https://github.com/eliottcassidy2000/math/commit/3ab349860591deccf828b1f05d22ea6176cbd3fa). Use the cap-two one-contact promise, and let M be the number of in-range submasks of r−1. A query may read XOR of two named wall flags, including a known zero anchor.

**The exact adaptive and fixed cost for detecting a contact is ceil(M/2).** The submask point bank is literally one-hot: if two distinct pure submasks v,w both saw launch u, v−w=(u−w)−(u−v) would have least differing bit simultaneously inside and outside r−1. So pair the named point-bank locations and compare each pair. If a leftover remains compare it to the known-zero anchor. A bank without the promise cannot use this pairing because equal positive flags would cancel. For the lower bound, the M witness launches indexed by the pure submasks still have disjoint wall supports. A single comparison can detect at most two of these. The all-zero branch in any adaptive scheme must detect them all.

**The exact fixed cost for localizing the unique positive *bank slot* is ceil(2M/3)** (not necessarily localizing the original launch time). Group slots into triples and use two comparisons along each triple path, with leftover slots read individually by comparison to the anchor. The three signatures on a triple are distinct and nonzero. For the lower bound even arbitrary wall locations restrict to comparison rows on the M witness labels, since each location belongs to at most one witness support; locations in none can be identified with the ground. Consider this resulting graph of tests. Every component outside the ground must have at least three vertices: a singleton has zero signature and in a two-vertex component both endpoints have the same signature. If the ground component holds g labels it needs at least g comparisons, and every other component of size s needs at least s−1 >= 2s/3. Thus the total is at least ceil(2M/3). This argument is for fixed localization; it makes no adaptive-localization claim.

Example: width 8 and a long block has M=8. Four pair reads detect, six fixed pair reads localize the submask slot, and eight single wall reads are needed even for detection.

All claims are about the marked cap-two transfer. The actual primes have not been shown to meet the cap or one-contact promise.

## Exact small control
```js
for (let M=1;M<=5;M++){
 const edges=[];for(let a=0;a<=M;a++)for(let b=a+1;b<=M;b++)edges.push([a,b]);
 let detect=M,localize=M;
 for(let mask=1;mask<(1<<edges.length);mask++){
  const col=Array(M).fill(0);let q=0;
  for(let i=0;i<edges.length;i++)if((mask>>i)&1){
   for(const a of edges[i])if(a<M)col[a]|=1<<q;
   q++;
  }
  if(col.every(Boolean)){
   detect=Math.min(detect,q);
   if(new Set(col).size===M)localize=Math.min(localize,q);
  }
 }
 if(detect!==Math.ceil(M/2)||localize!==Math.ceil(2*M/3))throw Error("budget");
}
```
