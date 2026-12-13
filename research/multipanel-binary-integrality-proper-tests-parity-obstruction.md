# All proper binary panels can be safe while the full contraction loses a bit

The [two-panel affine-support criterion](https://github.com/eliottcassidy2000/math/commit/e2871b2eb513e98a968ea4a49ab0409d4f914135) and the [two-panel census](https://github.com/eliottcassidy2000/math/commit/c423419b9125f1afb4f96629138f2876b159bf61) suggest asking whether safe lower-arity checks compose. Here the operation is a single normalized product at a shared uniform binary address, not a network of independently averaged two-port edges. The distinction matters.

Take k≥3 registered one-bit panels X_1,…,X_k on N=2^n addresses. Each panel is balanced and can be realized as a fixed coordinate after its own address permutation. A subfamily is safe if all its normalized mixed character coefficients are 2-adically integral. For a binary product the character coefficient at label subset T is E[(-1)^(sum_{i∈T}X_i)]. It has a power-of-two denominator and lies between −1 and 1. Therefore it is integral precisely when it is 0 or ±1.

## The only way for all proper tests to pass and the full test to fail

If every proper subfamily is safe but the whole family is not, the coefficient at the full parity is neither 0 nor ±1. No proper nonempty character may be constant: multiplying full parity by such a character gives another proper character with the same absolute coefficient, which would fail its test. Consequently every nonempty proper character has coefficient zero. In particular, **every proper projection is independent uniform** in any counterexample, even though the hypothesis only promised integrality.

Fourier inversion now forces the number of addresses giving panel word x to be
```text
c(x) = μ + a(-1)^(x_1+⋯+x_k),    μ = N/2^k,
```
where a is an integer as soon as μ is an integer. Proper independent uniform projections force N to be a multiple of 2^(k−1). If N=2^(k−1), the two multiplicities are nonnegative integers summing to one. One parity is then deterministic and the full test passes. If N=2^k they sum to two: the only outcomes are both one or one zero, so the full test also passes. Therefore N≥2^(k+1) is necessary. At that first size the only bad possibilities are parity multiplicities 3 and 1, in either order, and the bad coefficient is ±1/2.

The bound is attained for every k: let x_1,…,x_(k−1),u,v be independent fair bits. The first k−1 panels return the x_i; the last returns x_1+⋯+x_(k−1)+uv over F₂. The final panel is a coordinate of a bijection, since replacing x_1 by that output is invertible with the other coordinates kept. The full parity equals uv; all proper nonempty characters have a nonzero coefficient on some free x_i in their exponent and average to zero. For k=3 this is a 16-address example invisible to every pair, with exactly one bit lost in the joint read.

## Exact census conditioned on independent proper projections

Choose k independently uniform balanced binary maps (equivalently, first-coordinate reads after independent uniform address permutations), and condition on independent uniform proper projections. For n≥k, put h=2^(k−1). The conditional weight for a∈{−μ,…,μ} is proportional to
```text
1 / [ (μ+a)! (μ−a)! ]^h,  or equivalently  binom(2μ, μ+a)^h.
```
Indeed each incidence table labels the N distinct addresses in N!/∏_x c(x)! ways; every balanced map tuple allows the same number of lifts to address permutations. The full joint family is safe only at a=0,±μ. With three panels on sixteen addresses the five weights are 1,256,1296,256,1, so the conditional failure probability is 256/905.

For fixed k and a growing address space, **the conditional full success probability tends to zero**, with equivalent sqrt(h/(π μ)). Divide all weights by the central weight; for a=O(sqrt(μ)), the binomial ratio is asymptotic to exp(−a²/μ) locally uniformly after scaling by sqrt(μ). This follows directly by logging the product ∏_(j=1)^|a| (μ−j+1)/(μ+j). The same product is bounded above by exp(−a²/(2μ)) for |a|≤μ, by log(1−u)≤−u and μ+j≤2μ. Riemann sums thus give sqrt(π μ/h) for the normalizer. The two endpoint weights tend exponentially to zero. This conditional limit does not claim proper-uniform families themselves are common.

This obstruction disappears for a tree of independent address variables if each normalized contraction is separately integral and performed in sequence; the example has all panels reading the same marked address. It does not give a denominator for ordinary unnormalized matrix multiplication.

## Replay

```js
const assert=(x,m)=>{if(!x)throw Error(m)};
const pop=x=>x?1+pop(x&(x-1)):0;
for(let k=3;k<=8;k++){
 const N=2**(k+1),sum=new Array(2**k).fill(0);
 for(let x=0;x<N;x++){
  const X=x&((1<<(k-1))-1), u=(x>>(k-1))&1,v=(x>>k)&1;
  const Y=X|(((pop(X)&1)^(u&v))<<(k-1));
  sum[Y]++;
 }
 assert(sum.every((n,y)=>n===(pop(y)%2?1:3)),'explicit incidence');
 for(let a=1;a<sum.length;a++){
  const C=sum.reduce((s,n,y)=>s+(pop(a&y)%2?-n:n),0);
  assert(C===(a===sum.length-1?N/2:0),'marked Fourier check');
 }
}
function bin(n,r){let v=1n;for(let j=1;j<=r;j++)v=v*BigInt(n+1-j)/BigInt(j);return v;}
const mu=2,h=4n;
const w=Array.from({length:2*mu+1},(_,i)=>bin(2*mu,i)**h);
assert(w.join()==='1,256,1296,256,1','conditional census');
console.log({kChecked:[3,4,5,6,7,8],weights:w.map(String),safeNumerator:String(w[0]+w[2]+w[4]),total:String(w.reduce((a,b)=>a+b,0n))});
```
