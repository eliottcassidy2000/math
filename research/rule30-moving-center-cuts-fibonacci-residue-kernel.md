# A mod-3 spatial kernel inside the moving Rule 30 cut

[Euler's Rule 90 two-slab comparison](https://github.com/eliottcassidy2000/math/blob/09078cbeb85767ee2fd0f1e474b564d8ec1ad25f/research/euler-rule30-sparse-two-slab-rule90.md) keeps a fixed cut, and its [Pascal panel](https://github.com/eliottcassidy2000/math/blob/05a3f4ce74358558a1f06d19161e09db1a04e1b5/research/euler-rule30-wing-pascal-panel-exact-overlap.md) reads submasks of a fixed ray label. Summing over a moving interval of **center** cuts changes the kernel. An individual space-time forcing cell whose entire eligible cut range is included now contributes with coefficient depending **only on its physical column mod 3 and the scale M mod 3**, not on its time. Incomplete cells retain an explicit truncated Fibonacci read. This is an exact aggregate identity for actual Rule 30 forcing, not a proof that the unknown interior parity is nonzero.

## From one absolute source to all its cuts

Let M=2^k, choose integers −M<l≤u<0, and sum the center endpoints at 2M+δ for δ∈[l,u]. Use Rule 90 as the linear part, with actual source v_s(i)=u_s(i)(1+u_s(i+1)). The inherited vector gives zero at the center for every such δ, so only source cells contribute. Fix an absolute cell (s,i). Write

    K=M−1−|i|,   d₀=s−M−K.

If K<0 it never contributes. Otherwise at cut δ, the relative source time is r=s−M−δ. Propagation for M−1−r steps reaches the center only if r≤K and K−r is even. Put v=(K−r)/2. Then the complete eligible cuts are δ=d₀+2v, 0≤v≤floor(K/2). The coefficient there is

    binom(K−v,v) mod 2.

Indeed the Rule 90 coefficient is binom(M−1−r,v), using the smaller of the two symmetric step counts. Since 0≤v<M, Lucas reads only the lower k bits of the first argument, which agree with those of −1−r. Over F₂, binom(−1−r,v)=binom(r+v,v)=binom(K−v,v). All r in the displayed eligible range are within the slab. Therefore the contribution on an arbitrary interval of cuts is the sum of the same coefficients over

    max(0,ceil((l−d₀)/2)) ≤ v ≤ min(floor(K/2),floor((u−d₀)/2)).

Equivalently it is the parity of the retained v with v AND (K−2v)=0. This is the moving-cut version of the fixed-label Lucas test: the label is now K−v, not fixed.

## The completed region is a spatial periodic stencil

If the whole eligible range lies in [l,u], the polynomial of cut indices is

    z^d₀ P_K(z²),  P_K(w)=Σ_v binom(K−v,v) w^v,

with P₀=P₁=1 and P_K=P_(K−1)+wP_(K−2). At w=1 it is F_(K+1) mod 2, with sequence 1,1,0 repeated; thus only columns with M−|i| not divisible by 3 survive in the completed region. The natural geometry is exact: an eligible cell is complete iff l≤s−2M+|i|+1 and s−M−((M−1−|i|) mod 2)≤u. The other eligible cells retain the two-sided truncation above. The binomial coefficient also counts placements of v disjoint dimers on a path with K vertices, giving a literal Ferrers/Fibonacci compression rather than a probabilistic independent-mask analogy.

One can retain cut residues mod q instead of summing them: compute P_K(z²) mod z^q−1 and rotate by d₀. For complete cells this is a purely periodic register in K, since the two-term update has unit determinant z². For q=3 the period is exactly 15 (replay below), while forgetting the residue label collapses it back to 3.

In the period-aligned comparison, apply this separately to each of the two slabs and retain only interior cells (a fixed ray strip is a fixed subset of space-time cells). An eventual central period would force equality of the two aggregate reads for every eligible interval of shifts. This replaces the full-cut portions by a three-residue spatial census; it does not justify discarding the incomplete cells or assuming the censuses differ.

## Exact replay

```js

function panel(M,l,u,s,i,q){
 const K=M-Math.abs(i)-1;if(K<0)return 0;
 const d0=s-M-K;
 let x=0;for(let v=Math.max(0,Math.ceil((l-d0)/2));v<=Math.min(K>>1,Math.floor((u-d0)/2));v++)
  if(((K-2*v)&v)===0)x^=1<<(((d0+2*v)%q+q)%q);
 return x;
}
function direct(M,l,u,s,i,q){
 let x=0;
 for(let d=l;d<=u;d++){
  const r=s-M-d,j=M-1-r;
  if(r<0||r>=M||Math.abs(i)>j||(j-i)%2)continue;
  const v=(j-i)/2;
  if((v&j)===v)x^=1<<((d%q+q)%q);
 }
 return x;
}
for(const M of [8,16,32,64])for(let l=-M+1;l<0;l+=3)for(let u=l;u<0;u+=5)
 for(let s=M+l;s<2*M+u;s+=2)for(let i=-M;i<=M;i+=3)for(const q of [1,3,5,7])
 if(panel(M,l,u,s,i,q)!==direct(M,l,u,s,i,q))throw Error([M,l,u,s,i,q]);
let a=1,b=1,p=[];
do {p.push(a);[a,b]=[b,b^(((a<<2)&7)|(a>>1))];}while(a!==1||b!==1);
if(String(p)!=="1,1,5,1,7,3,4,1,3,7,2,5,4,2,0")throw Error("period 15");

```

Archive lenses: [guarded Ferrers/Fibonacci code](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) keeps the nonadjacent register; [Gilbreath's mixed Pascal seam](https://github.com/eliottcassidy2000/math/blob/5b99766fc40575aff75e4738d2381b06cdc25d47/research/gilbreath-mixed-pascal-seam-near-primorial-scale.md) keeps the same physical source across mask changes; [two-ended Collatz barriers](https://github.com/eliottcassidy2000/math/blob/51756038056b69ff9fe603df4976a88d392824a8/research/collatz-two-ended-moving-barrier-removes-loglog.md) keep both cutoff positions. None identifies the source field with a prime field or gives a Rule 30 prize.
