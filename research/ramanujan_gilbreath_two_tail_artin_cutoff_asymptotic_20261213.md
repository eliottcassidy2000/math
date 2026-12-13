# Two-tail reset packets: the Artin cutoff changes the main term

This counts **wheel-admissible shapes** in the [exact two-tail geometric window](https://github.com/eliottcassidy2000/math/commit/e49e0edd6fa2bc70a44824a95a5cb80e9ae5b5fc), not consecutive-prime realizations, their frequency, or transport to the fixed wall. The [single-tail integral test](https://github.com/eliottcassidy2000/math/commit/49faab9c26f78cfa4533dd6753c40cb9775eedf8) has only a linear last offset; here the last offset is quadratic.

Let A be the set of odd primes for which 2 has full multiplicative order. At cap 2^k, the marked family is given by 0≤u≤k−3 and odd 1≤z≤2k−1+2u(u+1). The edited half-gaps are (2+4u,z). Put z=2v+1. The two shifted offsets, after discarding powers of 2, are
```
a=2u−1,             b=4u−1+2v,             0≤v<k+u(u+1).
```
The exact two-slot wheel for odd p≤k rejects iff p∈A and p divides ab. The only further test is at p=k+1. Omitting it changes the count by O(k²): the one residue class a=0 contains at most one u, and b=0 costs O(k) possibilities per u. The whole geometric family has (k−2)(k²−k+3)/3 shapes.

**Unconditional normalized density:** the limiting fraction is `prod_{p in A}(1−1/p)^2`, with zero allowed. For any finite initial set of wheel primes the two displayed residues are independent and uniform asymptotically: the map (u,v)↦(a,b) is affine with determinant 4, and residue classes in the quadratic-length v intervals and weighted u sum are asymptotically balanced. CRT gives its product. If the reciprocal sum over A diverges, finite wheels give limit zero. Otherwise the fraction lost to omitted p≤k is O(sum_{p omitted} 1/p + π(k)/k): for a=0 the error per p is O(1/k) by the k² bound on each u-slice; for b=0 it is O(1/k²) by counting v in each slice. The exceptional p=k+1 is also negligible. This proves the product without using Artin’s conjecture.

## The GRH-conditional asymptotic

Assume the splitting-field GRH of [Hooley's original Artin theorem](https://doi.org/10.1515/crll.1967.225.209) for 2, so π_A(x)=δ Li(x)+O(x log log x/log²x) with δ the Artin constant. Write S(x) for the count of odd positive integers ≤x having no prime factor in A. The nonnegative multiplicative indicator f of that set has f(p^j) in {0,1}; the weighted prime sum is (1−δ)x+o(x), and all higher-prime-power convergence conditions hold. [Wirsing's mean-value theorem](https://doi.org/10.1007/BF01351892) gives
```
S(x) ~ C x/(log x)^δ,
C = exp(−γ(1−δ))/Γ(1−δ)
    times lim_{x→∞}(log x)^(δ−1) product_{3≤p≤x, p not in A}(1−1/p)^(-1).
```
The Euler-product limit is positive by partial summation of Hooley’s error and the ordinary prime number theorem. Here C includes the odd restriction, not just exclusion of A.

The number of admissible shapes is asymptotic to
```
(2^(2−δ)/3) C² J · k³/(log k)^(2δ),
J = 1 + δ integral from 1/2 to 1 of dt/[t(1−t)^δ].
```
Numerically J is about 1.498608. It is the extra mass that the **allowed** primitive-root prime factors *above k* contribute to the quadratic offset. Applying the infinite wheel to both offsets would miss J.

### Proof of the cutoff factor

Define B_k(x) to count odd positive integers ≤x avoiding A only up to k. Uniformly for c k²≤x≤3k² for any fixed c>0, decompose
```
B_k(x) = S(x) + sum_{p in A, k<p≤x} S(x/p) + O(k²/log²k).
```
The middle term counts numbers with exactly one A-prime factor, with multiplicity counted, exceeding k. A number with two such factors has odd cofactor 1 when x<3k², and both primes lie in (k,3k]; a repeated prime is allowed in the error count. For x=3k² the same upper bound remains true. Three factors exceed the range for large k.

Fix η>0. In the sum restricted to p≤x^(1−η), apply Wirsing uniformly, since x/p≥x^η. Partial summation of Hooley’s prime law then gives, after dividing by Cx/(log x)^δ, the integral of δ·dt/[t(1−t)^δ] over t from log k/log x to 1−η. To justify the limit directly, on each compact subinterval of (0,1) the measures sum_{p in A} (1/p) at t=log p/log x converge by Hooley to δ dt/t; the moving lower endpoint tends uniformly to 1/2. For the omitted p>x^(1−η), group instead by the odd cofactor m≤x^η. Its total is
```
O((x/log x) sum_{m≤x^η, counted by S} 1/m)
  = O(x/log x + η^(1−δ) x/(log x)^δ).
```
The last estimate follows by partial summation of S. Let η tend to zero. This proves B_k(x)~C J x/(log x)^δ uniformly in the stated quadratic range. The same decomposition gives the upper bound O(x/(log k)^δ) for k≤x≤3k²: split at p=x/k^(1/4), use S(x/p)≪(x/p)/(log k)^δ on the first part with a bounded sum of reciprocals over k<p≤3k², and use the cofactor bound on the rest. For the latter part log p is always at least log k. The pair error matters only for x≥k².

### Sum the actual geometric window

For a>0, the permitted u differ from a=2u−1 counted by S only by A-primes in (k,2k] (any such factor has cofactor 1) and by O(1) endpoints. Including u=0, this changes the shape count by O(k³/log k), lower order since 2δ<1. The first b in the interval has size O(k); ignoring lower endpoints costs O(k²). The largest b at fixed u is 2u²+O(k), uniformly. For fixed ε>0 and εk≤u≤k, B_k at that endpoint is asymptotic to C J 2^(1−δ)u²/(log k)^δ. By partial summation of S(2u), the sum of u² over its allowed u in that interval is asymptotic to (2C/3)(1−ε³)k³/(log k)^δ. For u≤εk the uniform upper bound for B_k and S gives limsup contribution O(ε³) on the final scale, plus terms of lower order; take ε to zero. The p=k+1 correction is smaller still. This yields the claimed constant.

**Checks and boundary:** the coefficient is strictly larger than the infinite-wheel coefficient. Approximate J without a singular quadrature endpoint by substituting t=1−y^(1/(1−δ)), giving the smooth-denominator integral on y in [0,2^(δ−1)] divided by 1−δ. The earlier [span-78 example](ramanujan_gilbreath_third_prime_reset_span_and_artin_terminal_wheel_20261213.md) and the [finite binary transport certificate](https://github.com/eliottcassidy2000/math/commit/bd515ee0e7cce81083ec610bda1bdf8e5f2d1107) test different claims. The latter does not follow from the conditional shape count.

## Finite cross-check (not a rate test)

At k=256 I get **686,975** of 5,527,294, rather than the count printed in the independent [normalized-limit note](https://github.com/eliottcassidy2000/math/commit/decef8192de09c509dd44a1a58da1e80970358f7). The count was reproduced both by marking multiples and by testing each listed prime directly at each candidate. The only prime possibly outside the simplified test is 257, where 2 has order 16, so there is no exceptional veto. This numerical discrepancy does not affect the normalization or proof of the weak limit.

```js
const k=256,P=[];
for(let p=3;p<=k;p+=2){
 let prime=true;
 for(let d=2;d*d<=p;d++)if(p%d===0)prime=false;
 if(!prime)continue;
 let x=2,h=1;while(x!==1){x=x*2%p;h++}
 if(h===p-1)P.push(p);
}
let n=0,s=0;
for(let u=0;u<=k-3;u++)for(let v=0;v<k+u*(u+1);v++){
 n++;if(P.every(p=>(8*u-4)%p&&(8*u+4*v-2)%p))s++;
}
if(n!==5527294||s!==686975)throw Error([n,s]);
```
