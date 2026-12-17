# Exact two-append Gilbreath test priced by height, not by the ceiling

The [matching veto and exact tail criterion](https://github.com/eliottcassidy2000/math/blob/f41751c5550fa504ac8882206b58c914b3089701/research/gauss-gilbreath-two-append-matching-veto.md) separate a fast sufficient test from the true minimum of a folded tail. The exact criterion can be evaluated for **every depth at once**, without enumerating old appends. For an old hole-free edge of length L and maximum driver B it costs O(LB) operations and O(B) working space, instead of scanning an append interval of length 1+Σa_i. It returns a concrete bad first append if the condition fails. For testing only drivers of height at most H, the same method uses O(LH), even if some other drivers exceed H.

## Proof

Write a_i for the old drivers and S_i=Σ_(j≥i)a_j. Let F_i(x) be the sum of all orbit values starting from x at index i, including x through the terminal value. Then

    F_L(x)=x,    F_i(x)=x+F_(i+1)(|x−a_i|).

At index i≤L−2 the exact veto tests a_i≤1+min F_(i+2), with the minimum over [0,S_(i+2)+1]. Indeed one can choose z_(i+1)=a_(i+1)+x and z_i=a_i+z_(i+1), and realize them by the all-positive prefix branches. Conversely z_i−z_(i+1)≤a_i for all paths; for a subceiling append, z_(i+1)≤S_(i+1)+1 because every old suffix stays hole-free. Its next orbit value is therefore ≤S_(i+2)+1 since a_(i+1)≤S_(i+2)+1. The last nonterminal index automatically passes because the hole-free premise gives a_(L−1)≤1.

For x≥S_j all folds in that suffix are subtractions and the sum is increasing. Thus the restricted minimum equals the unrestricted one over x≥0. Values x>H cannot produce a sum below H because the sum includes x. It follows that one can keep only x=0,…,H, clipping every sum to H and assigning the clipped value H to any out-of-range continuation. This is exact for testing a_i≤H. The minimizing x for an actual failure satisfies x≤S_(i+2), so x+Σ_(j≤i+1)a_j is a valid old append that creates a new hole at i. Retain the current two DP rows and their minima/argmin in a short rolling queue to emit witnesses during the sweep. The indexing and witness reconstruction were checked against all appends on the 10,717 hole-free edges of lengths 1–7 with drivers in 0,…,4.

This improves the sufficient matching test strictly. For example (3,1,0,1,0) has ceiling 6. At its first gate the suffix matching weight is only 1, while the exact folded-tail minimum is 2. The exact test certifies every append 0,…,6. The relaxation can be arbitrarily loose in general: one driver of size b between runs of zero drivers produces a matching value b but a minimum folded sum b times the smaller number of repeated state values on either side. This example is a statement about the relaxation, not an actual prime edge.

### Rolling replay (returns one bad depth and hypothetical half-gap, or null)

```js
function veto(a,H=a.reduce((m,v)=>Math.max(m,v),1)){
 let F=Uint32Array.from({length:H+1},(_,x)=>x);
 let m1=0,m2=0,w1=0,w2=0,S=0;
 const total=a.reduce((s,x)=>s+x,0);
 for(let i=a.length-1;i>=0;i--){
   if(i+1<a.length&&a[i]<=H&&a[i]>1+m2)
     return [i,total-(S-a[i+1])+w2];
   const G=new Uint32Array(H+1);let m=H,w=0;
   for(let x=0;x<=H;x++){
     const y=Math.abs(x-a[i]);G[x]=Math.min(H,x+(y<=H?F[y]:H));
     if(G[x]<m){m=G[x];w=x;}
   }
   F=G;[m2,m1]=[m1,m];[w2,w1]=[w1,w];S+=a[i];
 }
 return null;
}
```

The premise is a hole-free old edge. The dimension H cap tests a bounded driver range, not the actual next-prime ceiling, and even the unrestricted exact test does not imply indefinite renewal.
