# The closed parity bank changes size at logarithmic repetition

The [permanent biased-parity memory](https://github.com/eliottcassidy2000/abstract-structures/blob/0a8ad82dfbc10390d06ca21468bf535ebe937eed/abstract-concepts/gilbreath-closed-gate-permanent-parity-memory.md) forces a full bank for the whole future. The [one-block stochastic bound](https://github.com/eliottcassidy2000/math/commit/1f43a16b1a2d0ad6e74a1b5a0446b1d2195345ec) instead uses a finite horizon. Between them, ask how many repetitions of a dyadic period make the finite approximation require **all** closed-history states, not just exponentially many. A likelihood-ratio mixture and a decoding witness give a logarithmic transition bracket.

Fix dyadic N≥2, p in (0,1) other than 1/2, and let c=1−2p. Take R full periods of a closed-gate future, so there are RN future outputs. Inverse Pascal is a common bijection of the observed parity word. After it, each old parity bit x_i is read R times through independent Bernoulli(p) XOR noise, and distinct coordinates have independent noises. Old x ranges over the nonzero N-bit vectors. A forecast bank may be arbitrary common distributions; every x may choose any mixture of them. Error is TV uniformly over x, with target 0<epsilon<1/2.

## Fewer than the full bank below a logarithmic number of periods

Keep just the 2^(N−1) laws for odd Hamming weight x. For any omitted (nonzero even) x, use the uniform mixture over the N laws reached by flipping exactly one bit of x. Every neighbor is in the bank. Under the target law P_x, the likelihood ratio of this mixture is the mean of N independent identically distributed variables L_i, each the ratio for flipping one coordinate's R-fold readout. In particular
```
 E L_i=1, E L_i² = (1+c²/[p(1−p)])^R.
 TV ≤ (1/2) sqrt(((1+c²/[p(1−p)])^R − 1)/N).
```
The numerator comes from the exact second moment of a single Bernoulli likelihood ratio, raised to R. The right side is enough to certify half-bank compression at a given finite width without any latent-bit decomposition.

One can extend the favorable asymptotic range without changing the bank. Put D=(1−2p) log((1−p)/p)>0, in nats. For every fixed delta>0 and fixed p, the half-bank error tends to zero when RD≤(1−delta) log N. To see this, truncate each L_i above b=N^(1−delta/2). Its truncated second moment is at most b, while the removed expectation is exactly the probability under the flipped law that log L_i exceeds log b. Therefore TV is at most sqrt(b/N)/2 plus this flipped-law tail. Under that law log L_i is a sum of R bounded iid terms with mean RD. Its variance is O(R), and the gap to log b is at least (delta/2) log N, so the tail is o(1).

The same half-bank construction has TV tending to one if R=O(log N) and RD≥(1+delta) log N. Test for any coordinate with L_i>N^(1+delta/2): by Markov and a union bound it almost never occurs under the target; under the mixture the planted flipped coordinate passes with probability tending to one by the same variance bound. This is a threshold for this mixture, not a converse against all small banks.

## Exactly the full bank above another logarithmic scale

Let h=2 sqrt(p(1−p))=sqrt(1−c²). Decode all N old bits by coordinatewise likelihood comparison with a fair random tie breaker. Each coordinate has error probability at most h^R/2: this is the equal-prior sum of minima bound min(a,b)≤sqrt(ab), and symmetry makes it the same under either bit. A union bound gives probability at least 1−N h^R/2 of decoding the full old word correctly.

If N h^R/2 < 1/2−epsilon, each approximate row must put probability greater than 1/2 on its own decoder output. By linearity some bank law must do so for that x. Since the decoder labels are exclusive, no bank law can meet that condition for two x. Hence **all 2^N−1 closed-history states are necessary**, even allowing stochastic weights and arbitrary bank laws; taking the exact rows attains it. The decoder is a stochastic kernel if ties are randomized, which is harmless because TV contracts and the sum of decoder probabilities is still one.

Thus for fixed p and epsilon the onset of full width lies on the order log N periods, hence N log N readings. Quantitatively the lower threshold scale from one-flip compression is log N/D and the sufficient full-width scale is log N/(−log h), with a constant-factor gap. Near fair parity both scales are of order log N/c² (the nonasymptotic second-moment bound also gives this order uniformly near fair). This is not an approximate online HMM, a statement about unconditional trajectory error, or a prime-gap law.

## Small replay

These 12 numerical enumerations check the exact mixture second moment and the two inequalities independently on the R-repetition product channel.
```js
let exact=0;
for(let N=2;N<=5;N++)for(let R=1;R<=3;R++){
 let p=.25, u=2**R;const t=Array.from({length:u},(_,w)=>{let a=w.toString(2).replace(/0/g,"").length;return p**a*(1-p)**(R-a)});
 const c=p*p/(1-p)+(1-p)**2/p;
 let tv=0, v=0, bayes=0;
 for(let w=0;w<u;w++)bayes+=.5*Math.min(t[w],t[u-1-w]);
 for(let w=0;w<u**N;w++){
  let a=w,prod=1,z=0,guess=1;
  for(let i=0;i<N;i++){
   const j=a%u;a=Math.floor(a/u);prod*=t[j];z+=t[u-1-j]/t[j]/N;
  }
  tv+=prod*Math.abs(z-1)/2;v+=prod*(z-1)**2;
 }
 if(Math.abs(v-(c**R-1)/N)>1e-9 || tv>.5*Math.sqrt(v)+1e-10 || bayes>.5*(2*Math.sqrt(p*(1-p)))**R+1e-10)throw Error([N,R]);
 exact++;
}
console.log(exact);
```
