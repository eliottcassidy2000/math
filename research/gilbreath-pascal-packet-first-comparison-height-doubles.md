# Matching the first gap comparisons doubles the leading height cost

At a rank-one plateau endpoint n=m+4, the [increasingness-only floor](https://github.com/eliottcassidy2000/math/blob/2fca7f918bc8b225dafd302dbe605d916334d209/research/gilbreath-rank-one-packet-exact-increasing-height.md) for a top perturbation 2(1−z)^m is 2^(m+1)+2m+7. Impose just one more layer: the two rows must have the **same signs of all comparisons between adjacent gaps**. The minimum common terminal value in this relaxed integer model is
    2^(m+2) + O(2^m / sqrt(m)).
The leading cost doubles, before requiring any deeper signs, any apex condition or primality. At order 14 the exact first-layer minimum is 75,347, versus 32,803 for increasingness alone.

## Midpoint and orientation identity

After the pinned 2,3, there are q=m+2 even gaps in each of the two rows. Their difference is the alternating packet ±2a_j, where a_j=binom(m+1,j), 0≤j<q. Let h_j be the midpoint of the two gaps. Being positive even gaps in both rows is equivalent to
    h_j = a_j + 2 + 2v_j,    v_j a nonnegative integer.
For each adjacent pair, the differences between the two rows' gap increments at that comparison have opposite signed offsets around the midpoint difference, of size a_j+a_(j+1). Equal comparison signs require that the higher midpoint exceed the lower by at least a_j+a_(j+1)+2; ties cannot match since the perturbations alternate nonzero. Orient the edge from smaller midpoint to larger. For an edge i→j this is exactly
    v_j ≥ v_i + a_i + 1.
The comparison with the first pinned gap 1 is automatically positive in both rows. Thus the common terminal value is 3+2^(m+1)+2q+2 Σ v_j, and the optimization reduces exactly to an oriented path. For fixed orientations the minimum v is the longest incoming path length with charge a_i+1 at the source of each edge.

## Sharp leading term and finite minima

For the disjoint adjacent pairs (0,1),(2,3),… an edge forces its high vertex to pay at least min(a_i,a_j)+1. Summing gives
    terminal ≥ 3+2^(m+2)+3q − Σ_j |a_(2j)−a_(2j+1)|.
The subtracted term is at most the complete variation 2(max a−1), by unimodality. Conversely orient all edges from even to odd and set even v=0 with odd v the larger neighboring charge. The sum of the even a equals 2^m (the full binomial row has equal even and odd sums), and replacing each matched charge by the larger adjacent charge costs at most the total variation. Hence
    terminal ≤ 3+2^(m+2)+3q + 4(max a−1)
for some pair satisfying this layer. As max a=O(2^m/sqrt(m)), the leading coefficient is exact. This upper bound does not pretend to realize deeper comparisons.

An exact orientation enumeration gives minima 35, 319, 75,347 for m=2,6,14. The replay computes incoming lengths from both directions on the path:
```js
const C=(n,k)=>{let r=1;for(let i=1;i<=k;i++)r=r*(n-i+1)/i;return r;};
for(const [m,expected] of [[2,35],[6,319],[14,75347]]){
 const q=m+2,a=Array.from({length:q},(_,j)=>C(m+1,j));let best=Infinity;
 for(let mask=0;mask<1<<(q-1);mask++){
   const l=a.map(()=>0),r=a.map(()=>0);
   for(let i=1;i<q;i++)if(mask>>(i-1)&1)l[i]=l[i-1]+a[i-1]+1;
   for(let i=q-2;i>=0;i--)if(!(mask>>i&1))r[i]=r[i+1]+a[i+1]+1;
   best=Math.min(best,l.reduce((s,v,i)=>s+Math.max(v,r[i]),0));
 }
 if(3+2**(m+1)+2*q+2*best!==expected)throw Error(m);
}
```
The midpoint preserves the marked coupling: these are two rows compared on **one** common orientation sheet, not independently minimized sign choices. Archive routes: [path gluing and named corners](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), [guarded adjacent choices](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md), and [separate levels of arithmetic comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md). The full Gilbreath apex or prime-tail height can still be larger.
