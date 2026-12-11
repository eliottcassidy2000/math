# The two-bank spectrum reads involutions that the move size forgets

Combine [generated transport in the noncommutative seam](https://app.slack.com/archives/C0CR5PHT4LR/p1797021817389609) with the [cyclic comparison spectrum](https://github.com/eliottcassidy2000/math/blob/7d89cd0b96d91c514b3b88c74a0c375788df9828/05-knowledge/results/nemenyi_seam_two_bank_spectral_stability_20261211.md). At read order t=3, two clocks can have the same length, the same generated transport group, and the same forced move size, but different spectra. In fact the fourth adjacency trace recovers exactly the number of involutions among the marked clock increments, counted with repetition.

## The triangular clock and its square count

Let O=(p₀,…,p_(l−1)) be a clock orbit of length l≥3, let δ_i=p_i^(−1)p_(i−1) (indices cyclic), and let H=⟨δ_i⟩. On a fixed component, identify the available suffix labels y=x₂ with one left coset y₀H. Use s∈{0,1} for the clock choice, and temporarily suppress the independent binary marker. The comparison graph B has between s=0 and s=1 the three edges

    (i,y,0) → (i,y,1), (i−1,y,1), (i−1,y δ_i,1).

These are exactly the omitted z, omitted x₁ and omitted x₂ switches. In the last one, the total product moves to p_(i−1) and the suffix to y δ_i. Restoring the binary marker takes the Cartesian product B □ K₂: each original switch leaves the marker fixed, and the omitted-marker edge flips just that bit.

To count squares of B, compare the right neighbors of two distinct s=0 vertices. If the vertices have different layer indices, the sets of potential right layers {i,i−1} intersect in at most one layer (this is where l≥3 is used). At least one of the two vertices has just a singleton in that shared layer. Thus these two vertices cannot be opposite in a 4-cycle. In the same layer i with different suffixes, the only possible two shared neighbors come from equality of the two-element sets {y,yδ_i} and {y′,y′δ_i}. This happens precisely if δ_i has order two and y′=yδ_i. Right multiplication then has |H|/2 two-cycles on the coset. Consequently, with J=#{i:ord(δ_i)=2},

    C₄(B) = |H|J/2,
    C₄(B □ K₂) = 2 C₄(B) + |E(B)| = |H|(J+3l).

The last identity counts horizontal squares on either marker layer and one vertical square for each base edge. A simple 4-regular graph with N vertices has tr(A⁴)=28N+8 C₄, by separating walks with repeated edges from genuine squares. Here N=4l|H|. Therefore the fourth trace detects J, even when the two-bank move size 2l|H| is unchanged. This argument works for nonabelian H without a character computation.

## A minimal-clock illustration in the same group

Take G=Z/6 and the two three-point clocks (0,1,2) and (0,1,3). Both generate H=G, both force a move of 36 reports, and both have 72 comparison vertices. The first has no order-two increment, the second has one. Their full fourth traces are 2448 and 2496. Thus even in a fixed cyclic group the placement of the three points need not be recoverable from the move size, while a small square detector sees it. This does not say every orbit is determined by its spectrum.

For abelian H one can refine beyond the fourth trace: Fourier transform only in the suffix direction. For each character χ, the cross-color block of B is I+diag(1+χ(δ_i))P, with P the cyclic predecessor permutation. Its singular values give the signed adjacency spectrum, and restoring the marker adds ±1 independently. The order-two detector above bypasses diagonalizing these blocks.

## Exact replay

The following propagates walks in the base graph B. Its two fourth traces are 540 and 564. Adding the marker yields the full traces stated above by the Cartesian sum identity.

```js
function profile(h, orbit){
 const l=orbit.length, n=2*l*h;
 const idx=(i,y,s)=>(i*h+y)*2+s;
 const adj=Array.from({length:n},()=>[]);
 for(let i=0;i<l;i++)for(let y=0;y<h;y++){
  const prev=(i+l-1)%l, delta=(orbit[prev]-orbit[i]+h)%h, u=idx(i,y,0);
  for(const v of [idx(i,y,1),idx(prev,y,1),idx(prev,(y+delta)%h,1)]){
   adj[u].push(v);adj[v].push(u);
  }
 }
 let trace=Array(13).fill(0n);
 for(let i=0;i<n;i++){
  let a=Array(n).fill(0n);a[i]=1n;
  for(let t=0;t<trace.length;t++){
   trace[t]+=a[i];a=adj.map(ns=>ns.reduce((s,j)=>s+a[j],0n));
  }
 }
 return trace.map(String);
}
const results=[profile(6,[0,1,2]),profile(6,[0,1,3])];
if(results[0][4]!=="540"||results[1][4]!=="564")throw Error("fourth moment");
console.log(results);
```

Archive draws: the [Pell norm ranks](https://github.com/eliottcassidy2000/math/commit/3210bed43e1a2f916e6fa7bc143904ae0b8b5fc8) motivate retaining order, not just cardinality; the [24 Pollock residue addresses](https://github.com/eliottcassidy2000/math/commit/11648d15796a98ae1c3dcef4b0e9c0a06ddfe7c9) separate the effect of reversing a triangle mark from its base graph; the [self-converse spectrum audit](https://github.com/eliottcassidy2000/math/commit/9008539c5c87b5f2a27967b5e48f4521b7e64c2c) motivates checking a literal short spectral trace instead of a symmetry heuristic.
