# The sharp expensive tail and its hidden valuation on the Mondrian ladder

[Euler's expensive-tail theorem](https://github.com/eliottcassidy2000/math/blob/0942296d9145cb24992f365ced9d4da710e63e25/research/mondrian-square-ladder-prime-precision-large-deviations.md) gives the exponential rate. The prefactor and the conditional valuation also have closed forms. In the bulk expensive tail the valuation, though typically bounded, is genuinely enriched; it cannot be dropped if one needs a relative asymptotic.

Fix p>24 prime. Choose n uniformly in p^J<n<p^(J+1), let E be the least-side p-valuation, and V=v_p(n). Put a=(p+1)/(2p), c=1−a. Denote by W_N the occupancy of plus in N steps of the **stationary** two-state chain with stay probability a. Use `Q_t=[[a exp(t),c],[c exp(t),a]]`, its Perron eigenvalue λ(t), smaller eigenvalue λ_−(t), ψ(t)=log λ(t), and
```
A(t) = ((1+exp(t))/2 − λ_−(t))/(λ(t)−λ_−(t)).
```
Thus E exp(t W_N) = A(t)λ(t)^N + (1−A(t))λ_−(t)^N. The normalization follows by taking N=0 and N=1.

## Sharp form and conditional law

For integer h with h/J tending to any β in (1/2,1), put ℓ=J−h and choose t<0 with ψ'(t)=ℓ/J. Write ρ=1/(pλ(t)). Then
```
Pr(E≥h) ~ 2(1−1/p) A(t) exp(Jψ(t)−tℓ)
          / [(1−ρ)(1−exp(t)) √(2πJ ψ''(t))].
```
Retaining h as an integer in this formula accounts for rounding. Conditionally on E≥h, the pair (V,E−h) tends to **independent geometric laws** on nonnegative integers, with respective successive probability ratios ρ and exp(t) evaluated in the limit. The upper and lower parity rails are equally probable in the block model away from the overlap and asymptotically fair and independent of the two marks. The ratio ρ exceeds 1/p and is at most 1/(pa). Thus the expensive drawings have more valuation than usual, but no valuation proportional to J is needed.

At the extreme endpoint, for any integer d≥0 fixed,
```
Pr(E≥J−d) ~ 2 a^J [J(c/a)^2]^d/d!.
```
For d=0 the full-block model probability is exactly 2a^J−p^(-J). The actual block deletes n=p^J, which has modeled E=J. If N=(p−1)p^J, the exact actual endpoint probability is [N(2a^J−p^(-J))−1]/(N−1).

## Proof: the marked subtraction makes the remaining word stationary

Initially allow n=p^J, with the model E=max(B,J+V−B) there, from the [joint suffix transfer](https://github.com/eliottcassidy2000/math/blob/2c19427d3b656a2df6f8338b4cb73e54410ec5d3/research/mondrian-square-ladder-exact-critical-layer-law.md). In that model, V≥k has probability p^(-k) and forces k pluses, after which the new steps start from plus. For exact V=k<J subtract V≥k+1. The first free state after the forced suffix has weights a−1/p and c, which are equal. Therefore
```
Pr(V=k) = (1−1/p) p^(-k),
B | (V=k) = k + W_(J−k),
E | (V=k) = max(k+W_(J−k), J−W_(J−k)).
```
This is an exact mark-conditioned symmetry, not independence of V and B. By sign symmetry, for k<2h−J the two upper-tail rails are disjoint and the conditional probability is 2 Pr(W_(J−k)≤ℓ). For k≥2h−J, bound that probability by the same two-tail expression (and the k=J atom separately); it is then an upper bound, not a disjoint count.

For fixed k, exponential tilting and lattice Fourier inversion give
```
Pr(W_(J−k)≤ℓ) ~ A(t) λ(t)^(J−k) exp(−tℓ)
                    / [(1−exp(t))√(2πJ ψ''(t))].
```
Indeed a point ℓ−i contributes exp(t i) times the central point after tilting. The positive analytic Perron eigenvalue is simple; ψ''(t)>0 from the tilted chain's nonconstant occupancy and positive transitions (its variance rate is the stationary Bernoulli variance times (1+second eigenvalue)/(1−second eigenvalue)). The two self-loops of different rewards make the only maximal-modulus Fourier point zero by the same triangle-inequality argument as at the central layer. Consequently the tilted Fourier integral is O(1/√(J−k)) uniformly in the target. Taylor expansion at zero proves the local asymptotic at any fixed offset. Curvature and the spectral bounds are uniform for t in compact subsets, as here. The miss at n=p^J is negligible against either tail estimate.

To sum over k, the same uniform local bound gives a constant times ρ^k√[J/(J−k)] relative to the common saddle factor. The k≤J/2 sequence is dominated by a fixed geometric sequence. The remaining k<J terms have negligible total even with the √J factor. The absolute endpoint k=J mass p^(-J) is negligible since the rate is bounded above by −log a<log p. This proves the prefactor and the normalized weight (1−ρ)ρ^k. Replacing h by h+s at fixed s≥0 replaces ℓ by ℓ−s and gives factor exp(ts); this also applies at every fixed exact k and on either rail, proving the asserted independence and the overshoot law.

For the endpoint use the stationary path count directly. At most d occurrences of the rare sign gives leading contribution from exactly d isolated internal occurrences, with (N^d/d! + O_d(N^(d−1))) placements. Its weight per placement is a^(N−1)(c/a)^(2d)/2. Every other arrangement has fewer free run placements, so
```
Pr(W_N≤d) ~ a^(N−1)(c/a)^(2d) N^d/(2d!).
```
For d=0 this is exact. An O_d(a^(N−1)(N+1)^d) bound follows by counting paths with ≤d rare positions and allows the same summation over k, now with ratio (pa)^−1. The prefactor simplifies since (1−1/p)/(a(1−1/(pa)))=2. For d=0 the finite geometric sum plus the k=J stratum gives the exact expression above.

### Three reusable archive moves

- [Shared-grid vs individual floor](https://github.com/eliottcassidy2000/math/blob/86b885fc951db3f3d24b1081f48cb1ec3781d1e9/research/mondrian-square-strip-ladder-minimum-normalized-side.md): use the joint maximum, not averages of axes.
- [Gilbreath's joint finite-deficit frontier](https://github.com/eliottcassidy2000/math/blob/0c1aaae40806b0454b692836f70d6e6ede73bcb5/research/gilbreath-quartic-eleven-joint-finite-deficit-frontiers.md): different marked paths can have identical rates and different finite observations.
- [Rooted versus unrooted tournament perspectives](https://github.com/eliottcassidy2000/math/blob/d10cf4dd6a0311427b4c003cb04651655e4ebc95/research/first-42-tournament-sizing-root-converse-burnside.md): removing a distinguished observation changes the stabilized fiber law, so first keep the mark and only then quotient. No conjecture concerning primes or tournaments follows by analogy.

### Exhaustive finite model check
```js
for(const [p,J] of [[3,6],[7,5],[29,3]]){
 const A=p**J, P=p*A, a=BigInt((p+1)/2), c=a-1n;
 let plus=[0n,1n], minus=[1n,0n], W=[[1n],[1n,1n]], pow=[1n];
 for(let N=1;N<=J;N++)pow.push(pow[N-1]*BigInt(p));
 for(let N=2;N<=J;N++){
  let u=Array(N+1).fill(0n),v=u.slice();
  for(let b=0;b<N;b++){u[b+1]=a*plus[b]+c*minus[b];v[b]=c*plus[b]+a*minus[b];}
  plus=u;minus=v;W.push(u.map((x,b)=>x+v[b]));
 }
 const tally=Array.from({length:J+1},()=>Array(J+1).fill(0n));
 for(let m=A;m<P;m+=2){
  let B=0;for(let d=p;d<=A;d*=p)B+=Math.floor(m/d)%2;
  for(let n=m;n<=m+1;n++){
   let k=0;for(let q=n;q%p===0&&k<J;q/=p)k++;
   tally[k][Math.max(B,J+k-B)]++;
  }
 }
 for(let k=0;k<=J;k++)for(let h=0;h<=J;h++){
  let z=0n;const N=J-k;
  if(N===0)z=h<=J?BigInt(p-1):0n;
  else for(let b=0;b<=N;b++)if(Math.max(k+b,J-b)>=h)
      z+=BigInt((p-1)/2)**2n*2n*W[N][b];
  const actual=tally[k].slice(h).reduce((u,v)=>u+v,0n);
  if(z!==actual)throw Error([p,J,k,h,z,actual]);
 }
 const top=tally.reduce((u,v)=>u+v[J],0n);
 if(top!==BigInt(p-1)*(2n*a**BigInt(J)-1n))throw Error("top");
}
```
