# Reset jumps recover the leading Collatz phase measure

In the continuous small-wall affine model, write b=2^(−k)u with 1/4≤u<1/2, μ0(u)=F(u)/u, and let H(u) be the bounded second-order coefficient after the linear term and the k b² term. Replacing k by log₂(1/b) changes H by a continuous function and leaves the jumps unchanged. Let ΔH denote the right value minus the left value.

**Each jump is quantized.** If a phase is the representative of an odd numerator N>1, write m(N) for the number of finite raw-bit words from reset height 1/2, ending with an odd operation and landing at a dyadic rational of reduced numerator N. If none do, take m(N)=0. Its representative is u_N=2^(−2+{log₂N}). Then
```
−ΔH(u_N) / μ0(u_N) = m(N)/(2N).
```
In particular the jump at 5/16 is *exactly* μ0(5/16)/10, and at 19/64 it is μ0(19/64)/19. The two paths at numerator 19 are OO and EEEO. Even though they have different probabilities and reach different octaves, they contribute exactly the same jump. Equality here concerns the limiting second-order phase coefficient, not a finite-wall discontinuity of R.

**The jumps recover the first-order Mellin measure.** Put θ_N={log₂N}. Then the numerator-truncated jump measure satisfies
```
(1/log₂ M) Σ_{1<N≤M} [−ΔH(u_N)/μ0(u_N)] δ_{θ_N}  ⇒  ν/8 ,
```
where ν is the inverse-height-weighted distribution of the stationary post-odd phase. This is the same measure recovered from the leading profile by the [Mellin dictionary](https://github.com/eliottcassidy2000/math/blob/1dd714eaf48755c91068c5765c07fd8876daf234/research/hardy-collatz-escape-phase-mellin-inverse-dictionary.md). The divergence of the jumps has a precise logarithmic coefficient, not just infinite variation.

## Exact multiplicity and the disappearance of the word length

Use [Riemann's second-order jump formula](https://github.com/eliottcassidy2000/math/blob/80be609cf9b707518da7c9f5f639b257c8ee6f3e/research/riemann-collatz-second-order-phase-jumps.md). A length-t word ending in O has probability 2^(−t) and value x=N/2^(t+1), with N odd. At its phase the test g jumps by 1/(2x). Thus probability times jump is exactly 1/N; the coefficient in H is −μ0/2. Distinct odd integers cannot have the same dyadic phase since their ratio cannot be a nontrivial power of two. Also any terminal O at raw time t forms N=3n+2^t with n≥1, so there are only finitely many relevant lengths for each N. This proves quantization, including coincidences. The ledger starts with numerator 1, leaves the numerator unchanged on E, and applies N←3N+2^t on O. Since numerator never decreases, truncation by N≤M is exact.

## Logarithmic mass and the bounded periodic term

Let φ be any Lipschitz function on the phase circle. Write f(y)=φ({log₂ y})/y, and let Y_t have the post-odd height law conditional on the t-th raw operation being O, starting at X_0=1/2. Let Y be the stationary post-odd height. Expanding the same weights in the other order gives the exact identity
```
Σ_{1<N≤M} (m(N)/N) φ(θ_N)
 = (1/4) Σ_{t≥1} E[f(Y_t) 1{Y_t≤M/2^(t+1)}].
```
The factor 1/4 is from the terminal odd probability 1/2 and the denominator 2x. Coupling the trajectory from reset with a stationary start on common bits contracts any positive fractional moment with ρ(q)<1. Since Y_t,Y≥1/2 and f is bounded Lipschitz there, the smooth transient series
```
Dφ = (1/4) Σ_{t≥1} (E f(Y_t)−E f(Y))
```
converges absolutely.

Let L=log₂ M. One can replace Y_t by Y under the cutoff at the price Dφ+o(1). For t≤L−K, replacing each truncated term by the untruncated one in the transient difference costs O(2^−K): the discarded inverse-height weights are at most 2^(t+1)/M. For L−K<t≤L there are only O(K) terms, and the stationary post-odd law has no atoms. Weak convergence on this finite multiplicative window therefore applies uniformly to the cutoff, and its contribution to the transient tends to zero. For t>L both cutoffs are below 1/2. First let M→∞ with K fixed, then let K→∞.

In the stationary sum, count the lengths directly: there are max(0,floor(log₂(M/Y))−1) admissible t. Dropping the maximum for Y>M/4 costs O(1/M), since (1+log(Y/M))/Y is O(1/M) there. Therefore
```
Σ_{1<N≤M} (m(N)/N) φ(θ_N)
 = (E f(Y)/4) L + Dφ
   − (1/4) E[f(Y)(log₂ Y + 1 + {L−log₂ Y})] + o(1).
```
This proves the weak limit, first for Lipschitz tests and then by approximation for continuous ones, and gives a bounded one-periodic correction after the logarithm. For φ=1 that correction has first Fourier coefficient ν̂(1)/(8πi), because the nonzero harmonics of the fractional-part function are −1/(2πik). The [first Mellin pole certificate](https://github.com/eliottcassidy2000/math/blob/c7f7cf91b086c73fee93c1716824191e013e2cd4/research/cauchy-collatz-escape-first-mellin-pole-certified.md) shows it is genuinely nonconstant.

The [operator-ring affine address](https://github.com/eliottcassidy2000/math/blob/23741b2528822e9a926de3052c8d103bc139b1cf/research/collatz-operator-ring-zeckendorf-cylinders-exact-moment-recurrence.md) gives the numerator recurrence. The [crowded Pell critical moment](https://github.com/eliottcassidy2000/math/blob/9b7bcbfc4b23025386bd0fddb687b4af4da5cda5/research/hardy-erdos367-pell-menu-critical-moment-window.md) shares its harmonic truncation, but here the residue in the logarithmic clock remains as a phase correction. This sharpens [the dense downward jump theorem](https://github.com/eliottcassidy2000/math/blob/4e7556f2b0d591d3bbaa137ec65d46a0ba01f0ff/research/riemann-collatz-second-order-phase-dense-jumps.md) and does not imply integer descent.

```js
function ledger(limit){
 let S=new Map([[1,1]]);const mult=new Map();
 for(let t=1;2**t+3<=limit;t++){
  const T=new Map(S),p=2**t;
  for(const [n,m] of S){
   const k=3*n+p;
   if(k>limit)continue;
   T.set(k,(T.get(k)||0)+m);mult.set(k,(mult.get(k)||0)+m);
  }
  S=T;
 }
 return mult;
}
const r=ledger(100000);
if(r.get(5)!==1||r.get(19)!==2||r.get(89)!==2||r.get(259)!==3||r.has(13))throw Error('jump multiplicity');
let mass=0;for(const [n,k] of r)mass+=k/n;
console.log({phases:r.size,mass,weightedMean:mass/Math.log2(100000),examples:[5,19,89,259].map(n=>[n,r.get(n)])});
```
