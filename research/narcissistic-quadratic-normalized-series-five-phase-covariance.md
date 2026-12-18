# A five-phase covariance law for the even-base digit-prime chart

The [primitive two-digit chart](https://github.com/eliottcassidy2000/abstract-structures/blob/bb8b0b8bac3f14aa3c3cc0045058412b382988ea/abstract-concepts/narcissistic-primitive-prime-readout-pell-exceptions.md) identifies the empty chart at even base 2x with primality of f(x)=4x²+1. Compare the [parallel-twin local product](https://github.com/eliottcassidy2000/math/blob/18b975f1572787ac7538ddfabfc41dc9b765d951/research/hardy-littlewood-triangle-deficit-from-almost-all-parallel-quadruples.md): both problems have two forbidden roots per split prime, but the distance between them in this digit model depends on the square root of −1. Here is an unconditional statement about the local correction factors, not a prime-pair count.

For integer h≠0 define S(h) as the normalized Bateman–Horn product for f(x),f(x+h), divided by the square of the product for f(x). Equivalently take the absolutely convergent product over p≡1 mod 4 of
`F_p(h) = [1−(4−c_p(h))/p]/(1−2/p)² = 1+(p c_p(h)−4)/(p−2)²`,
where c is the size of the intersection of the two forbidden-root sets; all other primes contribute 1. The heuristic interpretation of separate prime densities is not used in this definition. For the underlying local factor convention, see [Tao's prime-model notes](https://terrytao.wordpress.com/2015/01/04/254a-supplement-4-probabilistic-models-and-heuristics-for-the-primes/).

**Theorem.** The mean of S(h) over 1≤h≤H tends to 1. For each fixed integer t≥0 the mean of S(h)S(h+t) tends to
```
C(t) = product over p≡1 mod 4 of [1 + (p W_p(t) − 16)/(p−2)^4],
W_p(t) = 6 if p|t, 4 if p|(t²+1), 1 if p|(t²+4), and 0 otherwise.
```
The three cases are mutually exclusive. Consequently the centered covariance is **negative at t≡±1 mod 5 and positive at t≡0,±2 mod 5**. No other split prime can reverse the sign fixed by 5. As rough numerical examples C(0),C(1),C(2),C(3) are 1.181, 0.863, 1.048, 1.049.

## Why only three congruences appear

The zeros of f mod a split prime are ±r with 4r²=−1. Put d=2r so d²=−1. The overlap c is 2 at h=0, 1 at h=±d, and 0 elsewhere. It has mean 4/p. Its unnormalized autocorrelation on the cyclic group gives coefficients 6 at zero, 4 at ±d, and 1 at ±2d, hence W above. Subtract the mean in each factor to obtain the displayed formula. The frequency-independent sign claim uses only elementary bounds: for all p≥13 the product of the factors is at least 1−16/(3·10³), by bounding the sum of 16/(p−2)^4 over all integers ≥13. Its upper bound is exp(6/(2·10²)+12/(3·10³))=exp(0.034). At 5 the factors for t≡0,±1,±2 are respectively 95/81,70/81,85/81. These inequalities imply the stated signs in all classes.

## Removing the finite wheel

For any fixed h≠0, exceptional primes (where c>0) divide h(h²+1). Off that finite set F_p=1+O(1/p²); at exceptions F_p=1+O(1/p). Each local factor is bounded away from zero uniformly in p and h. The absolute products and their partial products are bounded by a fixed power of log log(3H) for 1≤h≤H+t and fixed t: for p≤log(3H) use the standard prime harmonic bound; for larger exceptional p, their number is O(log H/log log H), since they divide a nonzero integer of size O_t(H³). The same bound applies to products having only an arbitrary subset of the factors.

Truncate at y=(log log H)^A with A larger than the fixed power just obtained for a two-product. The average sum of changes from omitting the tail is O_t(1/y+log log H/H). Indeed for y<p≤H there are at most three exceptional classes so their density in the interval is at most 3/p+3/H; for p>H the exceptional contribution at each h is O_t(1/H) by the bound on the size of h(h²+1). Away from the exceptional classes sum 1/p². Telescoping and the partial-product bound give o(1) on the mean, for either one or two products. The finite wheel period is at most exp(O(y log y))=H^{o(1)}, so the same max bound gives o(1) from the last partial period. The Chinese remainder theorem makes the means over the whole period exactly products of the local means. The covariance product converges absolutely since W is bounded and the denominator has degree four.

This separates the visible five-phase obstruction in the digit-based quadratic test from what the Hardy–Littlewood proof still needs: local covariance gives no estimates for simultaneous quadratic prime values or for actual twins.

## Exact local replay

```js
const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2;};
const mod=(x,p)=>((x%p)+p)%p;
const val=(x,p)=>mod(x,p)===0;
for(let p=5;p<=101;p+=4)if(prime(p)){
 const roots=Array.from({length:p},(_,x)=>x).filter(x=>val(4*x*x+1,p));
 const c=Array.from({length:p},(_,h)=>roots.filter(r=>roots.includes(mod(r+h,p))).length);
 const z=c.map(x=>p*x-4);
 if(z.reduce((a,b)=>a+b,0)!==0)throw Error("mean");
 for(let t=0;t<p;t++){
  const w=val(t,p)?6:val(t*t+1,p)?4:val(t*t+4,p)?1:0;
  const s=z.reduce((a,b,h)=>a+b*z[(h+t)%p],0);
  if(s!==p*(p*w-16))throw Error("lag");
 }
}
let v=Array(4).fill(1);for(let p=5;p<=10000;p+=4)if(prime(p))for(let t=0;t<4;t++){const w=val(t,p)?6:val(t*t+1,p)?4:val(t*t+4,p)?1:0;v[t]*=1+(p*w-16)/(p-2)**4;}text(v);
```
