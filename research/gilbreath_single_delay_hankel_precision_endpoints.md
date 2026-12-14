# Sharp endpoint precision and a uniform weak-bias radius for the Gilbreath clock

[Single-delay full rank](https://github.com/eliottcassidy2000/abstract-structures/blob/85d707d31075bd0f6eb24fb408b6b2966b249f26/abstract-concepts/gilbreath-one-marked-delay-full-hankel-rank.md) and [unshifted multi-lag rank](https://github.com/eliottcassidy2000/abstract-structures/commit/14edd8bd8a30ac213109aa0c9386c66e83d38db4) are exact statements. This note prices the operator perturbation of the first witness directly, rather than via the denominator of a determinant. It also distinguishes two endpoint degeneracies that look identical in |bias|.

For s=2^r, M=2s, let A_c be the M-by-M Hankel matrix with entry 1−c^K at phase i+j mod M, where K=2^popcount((i+j) mod s)+[(i+j) mod M<s]. The actual conditional-probability matrix is gamma A_c with gamma=(1−p)^(s+1)/2 for the cap-two model. All quantities below concern A_c; restoring gamma scales every singular value. An index reversal gives a Fourier-diagonal circulant, so these are its exact unnormalized discrete Fourier magnitudes.

## Uniform bound near the fair divided law

Put t=|c|. Phase n=s is the unique K=1. Every nontrivial Fourier mode is therefore a root of unity times c, plus terms of total magnitude at most
```
 t [(1+t) sum_(j=0)^r binom(r,j) t^(2^j−1) − 1]
 ≤ t [(1+t)^(r+1) − 1].
```
The inequality uses 2^j−1≥j. By reverse triangle, **sigma_min(A_c)≥t/2** for 0<t≤1/(3(r+1)), since e^(1/3)<3/2; the trivial mode is at least M(1−t), larger than t/2. This includes algebraic-unit biases in that interval. For fixed M the nontrivial magnitudes all equal t+O(t²) near c=0, and the trivial mode tends to M. Thus no estimate of the individual phases is needed to get this lower bound.

Entrywise errors of at most epsilon in the conditional probabilities have operator norm at most M epsilon. In the specified interval the square witness therefore remains invertible if epsilon<gamma t/(2M). This is a deterministic entrywise tolerance, not a statistical sampling theorem. In particular it does not remove the exponentially small all-even gate.

## Asymmetric deterministic endpoints

For each fixed M, as c tends to 1 from below all modes vanish linearly. The divided matrix A_c/(1−c) tends to the K-Hankel matrix, with
```
 sigma_min(limit) = sec(pi/M) for M≥4, and 1 for M=2.
 sigma_max(limit) = 2·3^r+s.
```
Indeed, put G(z)=sum_(n<s) z^n. The Fourier transform of K is
```
 (1+z^s) product_(i=0)^(r−1) (1+2 z^(2^i)) + G(z).
```
At odd frequency (z^s=−1) the magnitude is 2/|1−z|; its minimum is at the odd frequencies nearest the antipode. At nonzero even frequency G=0 and each factor in the product has modulus at least one, so the magnitude is at least two. The sum at z=1 is the largest by nonnegativity.

In contrast, at c=−1 the rank is **s+1**. The trivial mode is M, the s odd frequencies survive, and the s−1 nontrivial even frequencies vanish. To see this, write the nontrivial transform of c^K as
```
 (c+z^s) B(c,z), with B(c,z)=sum_(n<s) c^(2^popcount(n)) z^n.
```
At c=−1, B=G(z)−2. At a nontrivial even frequency G=0, so its magnitude grows from zero as 2(1+c)+O((1+c)²). At an odd frequency G−2=2z/(1−z) and the magnitude at the endpoint is 4/|1−z|. Thus, for r≥1, sigma_min(A_c)~2(1+c) as c approaches −1 from above. The r=0 matrix does not lose rank at −1, agreeing with s+1=M there.

These are fixed-width endpoint expansions and an explicit width-uniform weak-bias interval. They do not claim there are no interior holes; [lag 16 has real algebraic-unit cancellations](https://github.com/eliottcassidy2000/math/commit/ae5e2faba454556dd34ac9b3ce749ccdaaa1d5e8). They do not transfer iid output probabilities to the primes.

## Numerical replay

Direct trigonometric transforms of the endpoint derivatives and the weak-bias boundary, 1,022 checked modes:
```js
let count=0;
for(let r=0;r<=8;r++){
 const s=2**r,M=2*s,K=Array.from({length:M},(_,n)=>2**((n%s).toString(2).replace(/0/g,"").length)+(n<s));
 const mag=(xs,k)=>{let a=0,b=0;for(let n=0;n<M;n++){const t=2*Math.PI*k*n/M;a+=xs[n]*Math.cos(t); b+=xs[n]*Math.sin(t);}return Math.hypot(a,b)};
 const near1=K.map(x=>x), atMinus=K.map(x=>1-(-1)**x), derMinus=K.map(x=>-x*(-1)**(x-1));
 const near0=K.map(x=>+(x===1)), c=-1/(3*(r+1)), small=K.map(x=>1-c**x);
 let m1=Infinity;
 for(let k=0;k<M;k++){
  m1=Math.min(m1,mag(near1,k));
  if(k!==0 && Math.abs(mag(near0,k)-1)>1e-7)throw Error("near0");
  if(k!==0 && k%2===0){
   if(mag(atMinus,k)>1e-7 || Math.abs(mag(derMinus,k)-2)>1e-7)throw Error("negative endpoint");
  } else if(mag(atMinus,k)<1-1e-7)throw Error("unexpected zero");
  if(mag(small,k)<Math.abs(c)/2)throw Error("small bias");
  count++;
 }
 if(Math.abs(m1-(M===2?1:1/Math.cos(Math.PI/M)))>1e-7)throw Error("positive endpoint");
}
console.log(count);
```
