# The square ladder regenerates exactly when a prime power divides the tile count

[Source: exact critical-layer law](https://github.com/eliottcassidy2000/math/blob/2c19427d3b656a2df6f8338b4cb73e54410ec5d3/research/mondrian-square-ladder-exact-critical-layer-law.md).
[Stage arithmetic](https://github.com/eliottcassidy2000/math/blob/86b885fc951db3f3d24b1081f48cb1ec3781d1e9/research/mondrian-square-strip-ladder-minimum-normalized-side.md).
This keeps both marked axis valuations and treats conditioning on divisibility separately from conditioning on exact valuation.

Fix an odd prime p. For the actual ladder assume p>24 and a stage covered by the source formula; outside that range the following is an integer digit model. Use the strict block I_J={n:p^J<n<p^(J+1)}. Put m=n if n is odd, m=n−1 otherwise, B_J(n)=sum_{i=1}^J (floor(m/p^i) mod 2), V(n)=v_p(n), and E_J(n)=max(B_J(n), J+V(n)−B_J(n)). The two entries of the max are the marked axis costs from the stage formula, not independent samples.

## 1. A pointwise identity, not just a distributional limit

If p^k|n with 0≤k≤J, let z=n/p^k and s=J−k. Then z is in the strict block I_s, and

```
B_J(n)       = k + B_s(z)
J+V(n)-B_J(n) = k + s+V(z)-B_s(z)
E_J(n)       = k + E_s(z).
```

For i≤k the first k floors of m are odd: if n is odd they are n/p^i, and if n is even they are n/p^i−1. Beyond k, write m=p^k m' + d for m' the odd member of (z−1,z) and d either 0 or p^k−1. These low digits never affect later floors. This proves both marked identities.

Consequently, conditional on V≥k, subtracting k from both axis costs gives *exactly the smaller strict-block law*, including the same treatment of the left endpoint. For k<J and p>24 the smaller block also has actual ladder stages; for k=J the identity still gives E=J in the original block and uses the stage-zero digit model on the right. No claim is made that there is a perfect square with z<24 tiles. This also gives the Gaussian crossover for every sequence with s=J−k→∞: center at (J+k)/2 and divide by √s, rather than center at J/2 and divide by √J.

## 2. Asking for exactly k makes the first remaining sign fair

For k<J, conditional on V=k, after stripping k digits it suffices to analyze s=J−k and V(z)=0. In the full block the occupation chain starts at plus. Among the p possible bottom digits it stays plus with probability (p+1)/(2p). The condition V(z)=0 removes one of the even bottom digits, so the first remaining sign is **fair**. This is true for both choices z=m' or m'+1: the removed digits are respectively 0 or p−1. The high-digit sign and the rest of the chain have the original transition law, with stay probability (p+1)/(2p). The strict left endpoint was divisible by p in this smaller block, so excluding it has no extra effect.

Let Z_s be the number of plus signs in s stationary steps of that symmetric chain, counting the first fair sign. Then exactly
```
(E_J-k | V=k)  has law  max(Z_s, s-Z_s).
```
In particular the identity of the larger axis is fair conditional on any nontie value of E, and the chance of a tie is zero for odd s. For even s it is the central stationary occupation mass, asymptotic to sqrt(2(p−1)/(π(p+1)s)). For fixed r≥0 with parity matching s and along s→∞, the probability of at most (J+k+r)/2 is asymptotic to (r+1) times that central mass. This follows directly from the local estimate in the source: replacing its initial row by a fair row leaves the dominant Fourier amplitude at zero equal to one.

The exact size of the V=k class is (p−1)^2 p^(s−1) if k<J; if k=J there are p−2 tiles-count values and each has a tie at E=J. The limiting tie share below also appears in [this parallel marked-layer calculation](https://github.com/eliottcassidy2000/math/blob/8877d659841ad1b9a51995456dca54388ec0f925/research/mondrian-square-ladder-marked-valuation-at-the-optimal-layer.md). For example, the lowest even-block exponent J/2 cannot contain **any** count divisible by p. At the lowest odd-block exponent (J+1)/2 the V=1 share tends to 1/(2p+1); the numerator's one central site has weight (1−1/p)/p, while the two V=0 central sites have weight 2(1−1/p). The scalar critical-layer mixture alone does not retain the axis that paid.

## 3. Archive transfers and a real-prime check

- The [signed modular-table construction](https://github.com/eliottcassidy2000/math/blob/f18b1ed15f1eae4c60950eff9522219e9cbb019f/research/weil-collatz-signed-multiplication-table-arcs-and-exact-overlap.md) uses a retained signed lift to separate actual orbit behavior from wraparound. Here the affine removal keeps the actual digit suffix; replacing it by an independent draw before checking the exact valuation would incorrectly bias the first sign.
- The [Mondrian affine ray atlas](https://github.com/eliottcassidy2000/math/blob/f105b23715308d6f6a96a46807807aecc01a6bb3/research/twenty-four-structural-atlas-mondrian-affine-spectrum.md) retains primitive ratio before scaling. This supplies a second exact scaling dictionary, but scaling tile-count stages does not map their contact graphs.
- In the [actual consecutive-prime 9-run](https://github.com/eliottcassidy2000/math/blob/65e089c017ec70ce817af520167bdfbc62639f89/research/gilbreath-two-twelve-gaps-residue-zero-nine-consecutive-prime-witness.md), stripping the common class mod 6 commutes exactly with every absolute-difference fold (all post-first differences divide by 6). It does **not** give a new consecutive-prime tape. In the witness the reduced integers (p_i−5)/6 are offsets from 429686879 by 0,2,3,4,5,7,8,9,10; some are even and exceed 2. The opposite transfer, from occupation-clock regeneration to a uniform actual-prime bound, therefore fails at the new carrier. Prime guards and intervening-prime exclusions cannot be dropped.

## Exact replay

```js
function occ(p,j){
 let a=[1n],b=[1n],u=BigInt((p+1)/2),v=u-1n;
 if(!j)return [1n];
 a=[0n,1n];b=[1n,0n];
 for(let i=1;i<j;i++){
  const c=Array(i+2).fill(0n),d=c.slice();
  for(let q=0;q<a.length;q++){c[q+1]=u*a[q]+v*b[q];d[q]=v*a[q]+u*b[q]}
  a=c;b=d;
 }
 return a.map((x,i)=>x+b[i])
}
function ep(p,j,n){
 const m=n-(n%2===0);let B=0,V=0;
 for(let t=1,d=p;t<=j;t++,d*=p)B+=Math.floor(m/d)%2
 for(let x=n;x%p===0;x/=p)V++;
 return Math.max(B,j+V-B);
}
for(const [p,j] of [[3,8],[7,5],[29,3],[31,3]]){
 let hist=Array.from({length:j+1},()=>Array(2*j+1).fill(0n))
 for(let n=p**j+1;n<p**(j+1);n++){
   let q=n,k=0;while(q%p===0){k++;q/=p}
   for(let r=0;r<=k;r++)if(ep(p,j,n)!==r+ep(p,j-r,n/p**r))throw Error([p,j,n,r]);
   hist[k][ep(p,j,n)]++;
 }
 for(let k=0;k<j;k++){
   const m=j-k,w=occ(p,m),expected=Array(2*j+1).fill(0n)
   for(let b=0;b<=m;b++)expected[k+Math.max(b,m-b)]+=w[b]*BigInt((p-1)**2/2);
   if(hist[k].some((x,i)=>x!==expected[i]))throw Error([p,j,k,hist[k].map(String),expected.map(String)]);
 }
 if(hist[j][j]!==BigInt(p-2))throw Error('last layer')
}
```
