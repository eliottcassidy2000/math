# Typical exact Erdős–Straus row counts, uniformly over growing composite banks

**Proved.** Fix a reduced input progression modulo a fixed multiple of four, with p≡1 mod 4, and sample primes in (X/2,X]. Put L=log log X. Outside a set of relative prime proportion O((log X)^−1/100), **every** integer residual
```
3 ≤ m ≤ (log X)^(1/100),   m ≡ 3 mod 4
```
simultaneously has the following number C_m(p) of distinct unordered Erdős–Straus triples with smallest denominator x=(p+m)/4:
```
C_m(p) = [3 τ(x²)/(2 φ(m))] · [1 + O((log X)^−1/1000)].
```
This includes composite residuals, not just prime ports; gcd(x,m)=1 is automatic here. In particular all these rows work for almost every input in the progression. This is a typical **actual decomposition count**, not a factoring-free certificate or a claim that every p has any usable row. The sparse exceptional set is not excluded. For fixed prime ports, [Erdős's Fourier and valuation law](https://github.com/eliottcassidy2000/math/commit/56a97509f427c874e7ce68797ac65ed201111656) already gives this proportionality and a finer local limit. The contribution here is uniformity simultaneously through a growing composite-inclusive bank, with an explicit exceptional proportion.

## Exact integer count and character damping

For p>m, writing A=px, the two remaining denominators satisfy
```
(my−A)(mz−A) = p²x².
```
Both factors are positive since 1/y and 1/z are strictly smaller than m/A. Because x<p/2, both denominators exceed x. A divisor D of p²x² gives a solution exactly when D≡−px mod m: the complementary divisor then satisfies the same congruence. There is no fixed pair y=z, since that would require m|2px and gcd(m,px)=1. The p-adic exponent of D can be 0,1,2. Exponents 0 and 2 exchange under complement; exponent 1 pairs internally. If F(t) is the number of divisors of x² in unit class t, the exact count is
```
C_m(p) = F(−px) + F(−x)/2.
```
Thus one must retain valuation multiplicities, not merely the support of a divisor box. The replay compares the formula to actual denominator enumeration on both prime and composite m.

The normalized divisor distribution μ(t)=F(t)/τ(x²) is the product convolution of uniform valuations 0,…,2e at each prime factor ℓ^e of x. For each nontrivial character χ of the entire unit group modulo m, let Bχ be the reduced classes with Re χ≤1/2. Their proportion is at least 1/3: a zero average and a lower bound −1 force this. For ℓ in Bχ, consecutive valuation terms can be paired and the final singleton retained. The Fourier factor is at most
```
[2e |1+χ(ℓ)|/2 + 1]/(2e+1) ≤ ρ = (1+sqrt(3))/3 < 1
```
for **every** e≥1. This does not require primitive roots for composite m or need a separate squarefree sieve. If Sχ counts distinct prime divisors of x in Bχ, then |μ̂(χ)|≤ρ^Sχ.

## Uniform lower tail without factorial losses

Take even K=2 ceil(4L), and probe only auxiliary primes ℓ between z=exp((log X)^(1/8)) and y=X^(1/[5(K+1)]). For large X these exceed all m and the fixed input modulus M. Retain only ℓ in Bχ. The model variable S is the sum of independent indicators with success probability 1/(ℓ−1), representing p≡−m mod ℓ among reduced classes. Different rows need not be independent. Uniformly in m and χ the model mean
```
μχ = sum_ℓ 1/(ℓ−1)
    = (|Bχ|/φ(m))·(log log y − log log z) + o(1)
```
lies between L/4 and 2L for large X. For the uniform prime harmonic sum use partial summation in the classical Siegel–Walfisz range; here m≤(log t)^(2/25) for every t≥z. The usual uniform error, even summed over φ(m) classes, is o(1). See [the statement and use in Green's primal-progression paper](https://annals.math.princeton.edu/wp-content/uploads/annals-v161-n3-p11.pdf) and [Chapman–Chow's preliminaries](https://wrap.warwick.ac.uk/id/eprint/195534/1/arithmetic-ramsey-theory-over-the-primes.pdf).

Write Sχ for the actual number of these probe primes dividing x. Expand 2^−Sχ as the probability that none of its marked factors is selected by independent fair coins. Truncate inclusion–exclusion at even K for an upper bound (Bonferroni). A subset of probes contributes one squarefree product d and one reduced class modulo Md; the coefficient's absolute value is 2^−ω(d)≤1. Each d appears just once, not once per ordering, and d≤y^K≤X^1/5. The standard [Bombieri–Vinogradov theorem](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/S0010437X2500747X) therefore transfers this entire truncated sum from actual primes to the independent model, with O((log X)^−3) error after division by the number of input primes. Indeed sum the maximum progression errors at the two endpoints over moduli Md; each modulus has one weight bounded by one. The ratio between the Li prediction for the fixed input progression and its actual count is 1+o(1). 

For the model, the upper truncation differs from the exact product prod(1−1/[2(ℓ−1)]) by at most (μχ/2)^(K+1)/(K+1)!≪e^−2L. The product is at most e^−L/8. Markov's inequality now gives
```
Pr[Sχ < L/8] ≪ 2^(L/8)e^(−L/8).
```
There are O(e^(L/50)) pairs (m,χ), so after a union bound the exceptional proportion is O(e^−L/100). This is why an unordered sieve expansion matters: no growing moment's factorial bookkeeping is paid in the Bombieri–Vinogradov error.

On the remaining input primes all nontrivial coefficients are bounded by ρ^(L/8). Fourier inversion has relative error ≤φ(m)ρ^(L/8)≪e^−L/1000 since −log(ρ)/8>0.011. This is uniform in the residue readout, including the three signed targets of the moving input. Plugging into the exact count proves the announced theorem.

**Archive draws.** The [March marked tournament quotientope](https://github.com/eliottcassidy2000/math/commit/f4c73cdf0528c8a0d2346c6e71598554ce0addda) prompted distinguishing weighted cube vertices from their ordinary quotient; the [summer lifetime-before-quotient note](https://github.com/eliottcassidy2000/math/commit/c16e21a33f124c25f9f3e71787ffa7977879cfae) prompted preserving valuation multiplicity before a residue read; the [November Cayley composition defect](https://github.com/eliottcassidy2000/math/commit/94c2e49a2db9adbbcda96915810821842f3fc58a) prompted checking every character rather than assuming that one coordinate controls composition. The three archive results are analogies, not analytic inputs.

## Exact finite check
```js
const prime=n=>{if(n<2)return false;for(let i=2;i*i<=n;i++)if(n%i===0)return false;return true;};
const gcd=(a,b)=>b?gcd(b,a%b):a,mod=(x,m)=>(x%m+m)%m;
let ct=0,total=0;
for(let p=101;p<=1600;p+=4)if(prime(p))for(const m of [3,7,11,15,19,23,27,31,35,39,51,63,75,87]){
 if(p<=m)continue;const x=(p+m)/4,M=p*x,n=x*x;let leaves=[];
 for(let d=1;d*d<=n;d++)if(n%d===0){leaves.push(d);if(d*d!==n)leaves.push(n/d);}
 const B=leaves.filter(a=>a%m===mod(-M,m)).length,A=leaves.filter(a=>a%m===mod(-x,m)).length;
 const K=leaves.filter(a=>(p*a+x)%m===0).length;
 let direct=0;for(let y=Math.floor(M/m)+1;y<=Math.floor(2*M/m);y++){const U=M*y,V=m*y-M;if(U%V===0){const z=U/V;if(z<y||y<=x)throw [p,m,y,z];direct++;}}
 if(gcd(x,m)!==1||A%2||B!==K||direct!==B+A/2)throw [p,m,direct,A,B,K];ct++;total+=direct;
}
if(ct!==1512||total!==2529)throw Error([ct,total]);
```
