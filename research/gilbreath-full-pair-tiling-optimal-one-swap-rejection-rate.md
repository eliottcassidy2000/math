# Full two-site Lucas tilings attain the shell optimum with one swap

Read first the [exchangeable rejection atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/db37aab2c0fbbe9c150c9459822495b9d5886664), the [length-one Hall proof](https://github.com/eliottcassidy2000/math/commit/7ac376e08e3142e6c5c00a704add2242834fc1da), and the [untiled length-two counterexample](https://github.com/eliottcassidy2000/math/commit/1712413870cffc6ea4d730456c93e1163613ad64).

**Result.** For m disjoint two-site blocks tiling all 2m marks, let H be the parity of the number of all-one blocks. A fixed precomputed but word-dependent involution, using a single transposition on every accepted word, attains the optimal fair-rejection envelope in every Hamming-weight layer. It returns H. The obstruction from the unmarked middle of the end-pair example does not occur on a full tiling. In a literal Lucas band this includes all widths 2m with m a power of two; the matching theorem holds for any m. This is an exchangeable-input rejection rule, not an online AMM deadline solution or a distribution theorem for prime marks.

## The hidden weighted path

Fix weight w; write t for the number of full blocks. Then there are w−2t single blocks and m−w+t empty blocks. The bank of words with index t has size
```
c_t = 2^(w−2t) · m! / [ t! (w−2t)! (m−w+t)! ].
```
A swap that flips H either turns two singles into a full and an empty (t→t+1), or reverses that move. The group permuting blocks and the two coordinates in each block is transitive at fixed t. Between all consecutive nonempty banks there is such an edge. The bank graph is thus a path just as in the length-one proof, although individual edges now depend on AND rather than just coordinate selection.

Average a word-level vertex cover over these symmetries to give a fractional cover constant on each bank. The cost is unchanged, and each consecutive pair obeys the interval cover constraint x_t+x_(t+1)≥1. The randomized-threshold argument in the length-one proof rounds the fractional path cover without increasing its optimal cost. Here
```
c_(t+1) / c_t = (w−2t)(w−2t−1) / [4(t+1)(m−w+t+1)]
```
is decreasing on the support; the weights are unimodal. A maximum-weight independent set of a nonnegative unimodal path is a full parity class: condition on a peak, then greedily keep alternate positions from the peak outward on each monotone flank. Thus the minimum cover is the lighter parity bank, and the word-level graph has a matching saturating the minority output. Use that matching as the involution. Matching opposite outputs is necessary shell by shell for bias-uniform fairness, by uniqueness of the Bernstein-polynomial coefficients, so this one-swap rule is optimal even compared with unrestricted weight-preserving pairings.

## Sharp rejection exponent and the cost of a fixed swap bank

For θ in (0,1), let A=(1−θ)², B=2θ(1−θ), C=θ². The rejection probability of the shell optimum (hence also of the one-swap rule) is
```
R_m(θ) = sum_w | [z^w] (A+Bz−Cz²)^m |.
```
The signed coefficient already includes the Bernoulli probability of that weight layer. For h(z)=A+Bz−Cz², the elementary bounds
```
max_|z|=1 |h(z)|^m ≤ R_m ≤ sqrt(2m+1) · max_|z|=1 |h(z)|^m
```
follow from the triangle inequality, Cauchy–Schwarz and Parseval. Therefore the exponential rejection rate is exactly ρ(θ)=max_|z|=1 |h(z)|. Write u=cos t, then
```
|h(e^it)|²=(A+C)²+B²+2B(A−C)u−4ACu².
```
The maximizer is u=(1−2θ)/(2θ(1−θ)), clamped to [−1,1]. Equivalently, writing s=min(θ,1−θ),
```
ρ(θ) = 1−2s²                              if s ≤ 1−1/sqrt(2),
       sqrt(2)·(θ²+(1−θ)²)                otherwise.
```

At θ=1/2 the optimal one-swap rejection is 2^(−m/2+o(m)). First-success swaps on a predetermined disjoint pairing of the blocks have rejection (3/4)^(m/2) for even m: the two swapped bits must differ, and so must their two untouched partners. This gives strictly slower exponential decay even though both methods approach acceptance one. The improvement comes from **choosing the swap after seeing the word**, not from any higher allowed Hamming move.

The spectral formula itself extends to equal disjoint tiles of size a with h(z)=(1−θ+θz)^a−2(θz)^a, for the unrestricted shell optimum. For a≥2 its maximum modulus is strictly below 1: the constant and linear coefficients force phase z=1 for equality in the triangle inequality, where the negative top coefficient disagrees. No one-swap matching claim for a>2 is needed.

## Replay

Independent word-graph matchings at m=1,...,6 accept respectively 0,4,28,156,724,3320 equiprobable words out of 2^(2m), and saturate every minority layer.
```js
const pc=x=>{let c=0;for(;x;x&=x-1)c++;return c;};
function check(m){
 const n=2*m, D=Array.from({length:n+1},()=>[[],[]]), A=new Uint8Array(1<<n);
 for(let x=0;x<(1<<n);x++){
  let h=0;for(let j=0;j<m;j++)h^=+((x>>(2*j)&3)===3);
  A[x]=h;D[pc(x)][h].push(x);
 }
 for(const [L,R] of D){
  const M=new Map();
  function aug(x,U){for(let i=0;i<n;i++)if(x>>i&1)for(let j=0;j<n;j++)if(!(x>>j&1)){
   const y=x^(1<<i)^(1<<j);if(!A[y]||U.has(y))continue;U.add(y);
   if(!M.has(y)||aug(M.get(y),U)){M.set(y,x);return true;}
  }return false;}
  for(const x of L)aug(x,new Set());
  if(M.size!==Math.min(L.length,R.length))throw Error([m,M.size,L.length,R.length]);
 }
 return D.reduce((s,[L,R])=>s+2*Math.min(L.length,R.length),0);
}
if(Array.from({length:6},(_,i)=>check(i+1)).join()!=='0,4,28,156,724,3320')
 throw Error('census');
```
