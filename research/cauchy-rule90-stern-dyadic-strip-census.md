# Stern's array counts all Rule 90 hits in a dyadic boundary strip

Start Rule 90 at a single occupied site at 0. For a power of two P>W≥1, observe the strip |x|≤W over the full time shell P≤t<2P. At a given positive distance d≤W, the number of occupied cells over the shell is Stern's diatomic sequence a(d), with a(0)=0, a(1)=1, a(2n)=a(n), a(2n+1)=a(n)+a(n+1). The center is empty, so the complete strip contains exactly 2 Σ_{d=1}^W a(d) occupied cells. In particular:

    W=2^k:   both sides contain exactly 3^k+1 live cells.

Exactly W distinct times contain any occupied strip cell, regardless of the width being dyadic; those are precisely the last W times of the shell. Thus time support and spacetime volume are genuinely different counts. At dyadic width the sum above is exact, not asymptotic.

## From the stationary packet to three digits per bit

Use the [prior archive packet formula](https://github.com/eliottcassidy2000/abstract-structures/blob/9d2775359005872d082688cce4c75363c4a9fe00/abstract-concepts/rule90-stationary-center-exact-dyadic-packets.md) (see also [the signed impulse derivation](./cauchy-rule90-finite-disturbance-dyadic-packets.md)). At time 2P−q there is a live site at d>0 iff d=q+2s with s≥0 and s & (q−1)=0. For a fixed distance, rewrite it as d−1=(q−1)+2s. At each binary position choose nothing, a bit of q−1, or a bit of s, contributing respectively 0, 1, 2 times that place value. These choices are in bijection with the hyperbinary representations of d−1, and hence with the live times at d.

For the count h(N) of these representations, h(0)=1 and h(n)=0 for n<0. The low digit gives h(2m+1)=h(m), h(2m)=h(m)+h(m−1) for m>0. This proves h(N)=a(N+1) without invoking any representation theorem. No central hit is possible because the impulse kernel has no zero exponent at t>0. The dyadic sum follows by doubling: Σ_{d=0}^{2D} a(d)=3Σ_{d=0}^D a(d)−a(D) and a(2^k)=1. Finally q≤W is necessary for any strip cell and x=q is always live for q≤W (take s=0).

## Exact time-address law: one extra cell at the first row

Put W=2^k and number the last W rows chronologically by j=0,…,W−1, so t=2P−W+j. For h=W−1−j the nonzero spatial positions correspond to submasks s of W−1−h=j with 2s≤j. The involution s↦j−s stays among submasks. For j>0 it has no middle point: the least significant 1 of j would be below that of j/2, so j/2 cannot be a submask when integral. Exactly half the submasks pass. At j=0 the sole submask passes. Counting the two reflected sites, the exact row weight is

    2^popcount(j) + 1_{j=0}.

Compare [Littlewood's multiplicity-weighted Rule 150 clock](https://github.com/eliottcassidy2000/math/blob/ace7fc6ed58c33ca6a36b63ff7dcfc0a5200d1df/research/littlewood-rule150-report-renewal-and-dimension.md), which distinguishes temporal addresses from spatial word classes. Here a uniformly sampled live strip cell has a chronological address whose exact law is a mixture: with weight 3^k/(3^k+1), take k independent digits with one-probability 2/3 (the untrimmed Rule 90 population clock); with the remaining weight take the first row. The compression of the full shell to its final strip changes the count but not the rescaled limiting chronological law.

```js
for(let k=0;k<=10;k++){let W=2**k; for(let h=0;h<W;h++){let n=0,z=k;for(let b=h;b;b>>=1)z-=b&1;for(let s=0;h+2*s<W;s++)n+=+((h&s)===0);if(2*n!==2**z+(h===W-1?1:0))throw Error([k,h,n]);}}
```

## Growing observation bands

If 0<α<1, observe |x|≤floor(t^α) through time T, with the same singleton input. The number of live spacetime cells is Θ_α(T^(α log₂ 3)), but only Θ_α(T^α) distinct times contain a live cell. On each sufficiently large shell the variable-width band lies between the fixed widths floor(P^α) and floor((2P)^α), both less than P. Trap these widths between neighboring powers of two and use the exact counts. Summation over dyadic shells gives the upper bounds; a full shell with P comparable to T gives the lower bounds.

This distinguishes the kind of counting involved in Hardy's clipped *word classes* or Littlewood's Rule 150 report clock from literal live-cell occupancy. The three alternatives per bit are the same local no-carry geometry as the old [Gilbreath shell chart](https://github.com/eliottcassidy2000/math/blob/3745a4f807bfd7901434f02cb23442be339b5d8d/research/gilbreath_dyadic_wall_shell_rank_one_xor_per_scale_20261214.md), but no bound on integer prime differences follows. This note extends the existing stationary-packet result, which was already in the archive; it is not a Rule 30 or Gilbreath solution.

## Exact replay

Checks 4096 distances in the packet formula, all dyadic sums through W=4096, and the first seven strips against elementary local updates.

```js
const M=4096,a=new Uint32Array(M+2);a[1]=1;
for(let n=2;n<a.length;n++)a[n]=a[n>>1]+(n&1?a[(n>>1)+1]:0);
for(let d=1;d<=M;d++){
 let hits=0; for(let q=d; q>=1;q-=2) hits+=+((((d-q)/2)&(q-1))===0);
 if(hits!==a[d])throw Error(d);
}
for(let k=0;k<=12;k++){
 const W=2**k, P=2*W; let A=new Set([0]), plus=new Uint32Array(W+1);
 for(let t=0;k<7&&t<2*P;t++){
  if(t>=P)for(let x=1;x<=W;x++)plus[x]+=+A.has(x);
  const B=new Set();for(const x of A)for(const y of [x-1,x+1])B.has(y)?B.delete(y):B.add(y);A=B;
 }
 if(k<7&&plus.some((p,j)=>j&&p!==a[j]))throw Error(k);
 if(a.slice(1,W+1).reduce((s,v)=>s+v,0)!==(3**k+1)/2)throw Error(k);
}

```
