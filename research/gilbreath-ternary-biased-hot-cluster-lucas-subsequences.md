# Biased ternary high bits retain the depth's binary address

[Hadamard's Poisson-cluster law](https://github.com/eliottcassidy2000/math/blob/a422d4566594051f4e8533d0ca40f3fb85447656/research/hadamard-gilbreath-ternary-hot-cluster-compound-poisson.md) uses fair high bits conditional on an even cell. Keep the iid parity tape, with probability p of an even input, but let its high bit be Bernoulli(r), 0<r<1. Put β=2r(1−r). The rare active even runs still converge to Poisson proposals at the same intensity. **The mark distribution can now depend on the subsequence of depths**, not just on the parity density.

At depth 2^k, every fixed number of possible hot outputs in a single even run tends to iid Bernoulli(β). At depth 2^k−d for any fixed positive integer d, the first d bits are asymptotically fair and independent, and their d-th adjacent XOR difference is iid Bernoulli(β), independent of those initial bits. Interpret this as fair bits throughout if the output run has length ≤d. In particular at 2^k−1 the high-output process on an even run is a stationary Markov chain with flip probability β instead of an iid tape.

This is the synthetic iid family. It makes no assertion that actual cap-nine prime gaps have these input laws.

## Exact Fourier readout and a multiplicity bound

For ℓ outputs on the same active run, test a subset encoded by S(x) over F₂, degree <ℓ. By the [even-cone law](https://github.com/eliottcassidy2000/math/blob/5a4eecfd7b812d022a33397dc89068fb91173188/research/gauss-gilbreath-ternary-rule90-even-cone-law.md), its expected parity sign at depth t is
```
(1−2r)^wt((1+x)^t S(x)),
```
where wt counts nonzero coefficients. This is an equality before taking any limit.

If f has exact multiplicity n at x=1, then wt(f)≥2^popcount(n). To see it, write f=(1+x)^nQ with Q(1)=1 and split Q into its even and odd exponents. If n=2a, one of the two resulting polynomials in x² has exact multiplicity a after renaming the variable. If n=2a+1, absorb the extra factor 1+x before the split. In that case **both** resulting polynomials have exact multiplicity a, because their quotients take value Q(1) at 1. Induction proves the bound. In the other direction wt((1+x)^nQ)≤2^popcount(n)wt(Q) by the binary factorization of (1+x)^n.

Consequently for r≠1/2 the ℓ-bit law tends to iid fair bits **iff** popcount(t+a)→∞ for every a=0,…,ℓ−1. For sufficiency apply the weight bound at the exact multiplicity a of each S. For necessity use S=(1+x)^a, whose output weight is exactly 2^popcount(t+a). This separates which cancellation channels lose the mark and which retain it.

At t=2^k−d, multipliers S not divisible by (1+x)^d have popcount(t+a)→∞ for their exact a<d and hence a vanishing Fourier coefficient. When S is divisible, the coefficient polynomial is two disjoint copies of S/(1+x)^d for large k. Its parity sign is exactly (1−2β)^wt(S/(1+x)^d). These are the Fourier coefficients of the claimed process: the map from the output to its first d bits and its d-th differences is invertible, and the uniform kernel of the d-th difference makes all tests not divisible by (1+x)^d vanish. At a power of two the two disjoint copies occur for every S; fixed windows of length at most 2^k in fact have the stated iid law exactly.

## Two distinct compound Poisson limits

Conditional on an active parity run, the number ℓ of possible outputs has the positive geometric law (1−p)p^(ℓ−1). The original independent renewal-block/rare-event argument applies, since marks on distinct runs depend on disjoint bits. A bound p^ℓ on the run-size tail allows finite-window convergence to be summed over ℓ. With N(1−p)p^(t+1)→λ, the limit is compound Poisson with rate λ on proposals and the following mark generating functions:
```
t = 2^k:       H(z) = (1−p)(1−β+βz) / [1−p(1−β+βz)].
t = 2^k−1:     H(z) = (1−p) [1+z−2p(1−2β)z] /
                        [2(1−p(1−β)(1+z)+p²(1−2β)z)].
```
The second formula is the geometric series of the stationary two-state chain with a factor z each time its state is 1. Their means per active run are β/(1−p) and 1/[2(1−p)] respectively. Unless r=1/2, these two means differ, so already the cluster mean detects the subsequence. At fair high bits both generating functions reduce to Hadamard's law. Compare the [marked filtration atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): a coarse parity density erases the shifted multiplicities t+a, which are precisely the variables controlling the higher mark.

## Small coefficient check

```js
function pc(x){let n=0;for(;x;x&=x-1n)n++;return n;}
function mult(a,b){let t=0n;for(;b;a<<=1n,b>>=1n)if(b&1n)t^=a;return t;}
function power(n){let b=1n;for(let i=0;i<n;i++)b=mult(b,3n);return b;}
for(let ell=1;ell<=8;ell++)for(let d=1;d<=8;d++){
 const T=128-d;
 for(let j=1;j<1<<ell;j++){
  let h=BigInt(j),g=h,k=0;
  while(!(pc(g)%2)){let f=0n,y=g;for(;y;y>>=1n)f^=y;g=f;k++;}
  const w=pc(mult(power(T),h));
  if(w<2**pc(BigInt(T+k)))throw Error("multiplicity lower bound");
  if(k>=d){let S=h;for(let i=0;i<d;i++){let f=0n,y=S;for(;y;y>>=1n)f^=y;S=f;}
   if(w!==2*pc(S))throw Error("disjoint-copy limit");}
 }
}

```
