# The whole future sees a periodically censored binary translation

The [arbitrary-history covering bound](https://github.com/eliottcassidy2000/math/commit/6e24b7890ecc16780e9ba74c22de0a10573f78d4) distinguishes forecasts using one dyadic block. The [whole-future phase KL card](https://github.com/eliottcassidy2000/abstract-structures/commit/5cee4d1729fc81c9591afb5c7a6a7ab6e0c55c1b) varies where the cut is, producing a shear between biased-bit laws and generally asymmetric KL. Here the cut is **fixed**, and the known history varies. The exact whole-future geometry becomes a binary translation instead; KL is symmetric, and the information cost of recovering an unknown history can be read from the gate.

Use independent cap-two inputs, fair parity, divided even bit bias q in (0,1). Fix a cut of length N and compare two all-even feasible histories. Their raw divided prefixes x and x' are determined by their observed histories using the Pascal inverse. Let delta=x xor x'. Let P be the lower triangular Pascal matrix modulo two, and split it at N as
```
P = [ A   0 ]
    [ B   C ],
B_(j,i) = binom(N+j,i) mod 2.
```
Modulo two, P²=I: each (i,j) convolution factors as binom(i,j) times 2^(i−j), and the same holds in finite truncations. Thus C^(-1)=C and CB=BA. When the gate has not shut, undoing the same future block C turns a difference of old histories into translation by
```
m_j = (BA delta)_j.
```
That mask is periodic with period M=the least power of two at least N, by Lucas on i<N. At a dyadic cut N=M, B repeats the rows of A in order, so m_j=delta_(j mod N) for the **entire future**, not only the first block.

## Exact distances

The first fresh 1 is an observable stopping index J, of law Pr(J=j)=2^(−j−1). After it the tail is identical iid fair parity. In the stratum J=j, inversion leaves independent Bernoulli(q) bits with the first j mask entries XORed in one law. Write h=2 sqrt(q(1−q)), d=(1−2q) log((1−q)/q), w_j=sum_(i<j) m_i for 0≤j≤M, W=w_M. The whole-future KL in either direction and the Hellinger **affinity** are
```
 KL = d * sum_(i<M) 2^(−i−1)m_i / (1−2^(−M))
 Affinity = [sum_(j<M) 2^(−j−1) h^w_j] / [1−2^(−M) h^W].
```
For KL, a marked coordinate contributes d only if J>i; sum over its periodic copies. For affinity, conditional product affinities multiply, and averaging the common geometric stop law then summing by blocks gives the fraction. In particular the single-block KL at a dyadic cut is the entire KL times 1−2^(−N), for any history pair. The smallness of the correction is governed by the stop, not by approximate Pascal inversion.

## Sharp episode cost, no log K overhead

At dyadic cut N let an unknown deterministic old prefix have K≤N bits to recover, namely x_0,...,x_(K−1). We observe independent future episodes all conditioned on that same history; the cut and q are known, the history is hidden. For q≠1/2 and 0<eta≤1/8, the minimax number of episodes for probability at most eta of *any* bit error is
```
 Theta( 2^K log(1/eta) / (1−h) )
 = Theta( 2^K log(1/eta) / (1−2q)^2 ),
```
with universal comparison constants and K≥1.

For the upper bound, estimate bit i from its inverse-Pascal observation in episodes with J>i, treating all other episodes as a common erasure. The two marginal laws have affinity 1−2^(−i−1)(1−h). The likelihood comparison has each error probability at most the product affinity (use the square root likelihood ratio as a test bound); independence across episodes is sufficient, no independence between estimates is required. For E episodes put L=E(1−h)2^(−K). The sum of error probabilities is at most sum_(ell≥0) exp(−L 2^ell)≤exp(−L)/(1−exp(−L)). The one-bit costs are geometric; a uniform log K multiplier would overpay.

For the lower bound take two histories differing only at i=K−1. The full-law affinity a obeys 1−a≤(1−h) E[w_J]≤2(1−h)2^(−K), by 1−h^k≤k(1−h) and the periodic-mask formula. Also a≥1/2 from J=0. For E independent episodes the equal-prior error is at least a^(2E)/4 by the Cauchy–Schwarz inequality TV≤sqrt(1−a^(2E)). Since −log a≤2(1−a) on [1/2,1], any recovery procedure meeting the error requirement has E≥2^K log(1/(4 eta))/(8(1−h)). This bound permits observing each episode forever; a longer replay cannot remove the exponential penalty.

This estimates unknown-history recovery in the conditioned iid model, not forecast-state covering, an approximate HMM for one unconditioned trajectory, or an independence property of primes.

## Replay

The first 36,414 finite position checks verify the inverse block identity and periodic translation, at every width through nine, with a numerical geometric check of the whole-law affinity for each mask.
```js
let checks=0;
const sub=(a,b)=>(a&b)===a;
for(let N=1;N<=9;N++){
 const M=2**Math.ceil(Math.log2(N));
 for(let x=0;x<(1<<N);x++){
  const a=Array.from({length:N},(_,i)=>{let b=0;for(let j=0;j<N;j++)if(sub(j,i))b^=(x>>j)&1;return b});
  const mask=j=>{let b=0;for(let i=0;i<N;i++)if(sub(i,N+j))b^=a[i];return b};
  const off=j=>{let b=0;for(let i=0;i<N;i++)if(sub(i,N+j))b^=(x>>i)&1;return b};
  for(let j=0;j<3*M;j++){
   let v=0;for(let l=0;l<=j;l++)if(sub(N+l,N+j))v^=mask(l);
   if(v!==off(j)||mask(j)!==mask(j%M))throw Error([x,N,j]);
   if(M===N&&mask(j)!==((x>>(j%N))&1))throw Error("dyadic");
   checks++;
  }
  const h=.7;
  let w=0,one=0;for(let j=0;j<M;j++){one+=2**(-j-1)*h**w;w+=mask(j)}
  const W=w;let slow=0;w=0;for(let j=0;j<75;j++){slow+=2**(-j-1)*h**w;w+=mask(j)}
  if(Math.abs(slow-one/(1-2**(-M)*h**W))>1e-14)throw Error("affinity");
 }
}
console.log(checks);
```
