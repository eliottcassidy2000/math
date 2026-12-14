# Grouped wheel instability has a closed generating function and a Gaussian transition

Start from the [exact grouped inverse row](https://github.com/eliottcassidy2000/math/blob/27eefe462d765686de3425f4920b484f779a420b/research/gilbreath_grouped_wheel_all_distinct_inverse_noise_exact_20261214.md). Its integer inverse has no denominator. We compute the sharp worst-case amplification A(p,k) for the all-distinct count when every raw probe may have error at most one, and let the number k of named marks grow with the prime p. This is a different probe family from the [bounded-hole inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/b7ea94aabdfb2e0790fe4622abc5b3bfb0359fa9/cards/marked-ray-escape/gilbreath-bounded-wheel-inverse-noise.md), though both use the absolute inverse-row sum as the exact noise factor.

## Exact compression

For 2≤k≤p the factor is
```
 A(p,k) = k! [z^k] ((1-z)^(p+1)/(1-2z)) exp((p-2)z/(1-z)).
```
In the earlier inverse row, a retained set of s nonsingleton labels contributes a factor [z^(k−s)](1−z)^(p−s)exp((p−1)z/(1−z)), after the factorial weights. For s≥2 these coefficients are nonnegative by the logarithm test in that proof. The one missing case is the empty retained set s=0. Put F=(1−z)^p exp((p−1)z/(1−z)) and f_n=[z^n]F. Its differential equation (1−z)^2 F'=(p z−1)F gives
```
 (n+1) f_(n+1) = (2n−1)f_n+(p−n+1)f_(n−1).
```
Here f_2=(p−1)/2 and f_3=(p−1)/6. The recurrence proves f_k≥0 up to p (indeed slightly beyond) and hence no separate absolute value is needed for 2≤k≤p. The k=1 coefficient of the compact formula is not the one-mark norm.

The sum of the block-factorial weights on an s-set is the derangement count !s: put one cycle on each nonsingleton block. Thus the absolute row sum divided by k! is the coefficient of F(z) times the derangement exponential series evaluated at z/(1−z), namely exp(−z/(1−z))/(1−z/(1−z)). Simplifying gives the formula. It reproduces 117 and 193 at four marks on wheels 5 and 7, and provides a quadratic-time coefficient recurrence without enumerating partitions.

## The near-square regime k≈p

Let p tend to infinity through primes and let (p−k)/√p tend to a finite λ≥0. If Φ is the standard Gaussian cdf, then
```
 A(p,k)/(k! · 2^(k−p−1) · exp(p−2))  →  Φ(−λ/2).
```
In particular, when every available residue gets a named mark (k=p), the exact worst error grows as **p! exp(p−2)/4**. Integrality does not make this reconstruction numerically stable.

To prove the limit put A_p(z)=(1−z)^(p+1)exp((p−2)z/(1−z)) and H_p(z)=exp(3z)A_p(z). The logarithm of H_p has no linear coefficient and, at degree j≥2, coefficient (p−2)−(p+1)/j, which is nonnegative for p≥5. Consequently H_p(u/2)/H_p(1/2) is the probability generating function of S_p=Σ_(j≥2) jN_j, with independent Poisson N_j of means 2^(−j)((p−2)−(p+1)/j). The mean is p−7/2 and variance 4p−25/2 by differentiation. The centered, √p-scaled S_p tends to N(0,4): expand its log characteristic function to second order, using that the total third absolute moment of the individual Poisson jump intensities is O(p) by the geometric factor. This uses no approximation in the exact coefficient formula.

Now the coefficient of H_p(z)/(1−2z) is 2^k H_p(1/2) Pr(S_p≤k). Restore the factor exp(−3z), which convolves with the absolutely summable weights (−3/2)^j/j! after dividing by 2^k. For each fixed index j, Pr(S_p≤k−j) approaches Φ(−λ/2); extend by zero for k−j<0 and use dominated convergence. The sum of weights is exp(−3/2), so the final normalization is just 2^k A_p(1/2)=2^(k−p−1)exp(p−2). The model is a finite grouped phase measurement with programmable probes, not a distribution theorem for prime gaps.

## Exact coefficient check

~~~js
const fact=n=>{let v=1n;for(let i=2;i<=n;i++)v*=BigInt(i);return v;};
const choose=(n,k)=>{let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v;};
function egf(k,A,B){
 const a=[1n];
 for(let n=1;n<=k;n++){let v=0n;for(let j=1;j<=n;j++)v+=BigInt(A*j-B)*(fact(n-1)/fact(n-j))*a[n-j];a.push(v);}return a;
}
function closed(p,k){const a=egf(k,p-2,p+1);return a.reduce((z,v,j)=>z+v*(fact(k)/fact(j))*(2n**BigInt(k-j)),0n);}
function byBlocks(p,k){
 const D=[1n,0n];for(let s=2;s<=k;s++)D[s]=BigInt(s-1)*(D[s-1]+D[s-2]);
 let z=0n;
 for(let s=0;s<=k;s++){const g=egf(k-s,p-1,p-s)[k-s];z+=choose(k,s)*D[s]*(g<0n?-g:g);}
 return z;
}
for(let p=2;p<=45;p++)for(let k=2;k<=p;k++)if(closed(p,k)!==byBlocks(p,k))throw Error([p,k]);
for(let p of [5,7,11,23,47,97])console.log(p,String(closed(p,4)),Number(closed(p,p))/Number(fact(p))*4*Math.exp(2-p));
~~~
