# Sparse-length Jordan bank edge: second lattice correction and uniform saddle

2026-12-22. Complements [Euler's near-maximal length Gumbel edge](https://github.com/eliottcassidy2000/math/blob/f0b75ff912f76fe5eb8f0ccd9e295ec04d36fe69/research/euler-jordan-maximal-length-residual-gumbel.md) and Gauss's concurrent first sparse-length correction (Slack 1797919031.478739). The next critical scale d~n^(2/5) has a nontrivial quadratic correction to the simplex prefactor.

Fix c=b+1>=4. The exact mass/length count is

    a_c(n,d)=[q^s](1+q^(d+1)) product_(j=1)^d (1-q^j)^(-c),
    K=cd, W=c d(d+1)/2, B=c d(d+1)(2d+1)/6, s=n-W.

Here W is the forced staircase, B is the squared-weight sum. All results below count named bank pairs.

## Exact asymptotic throughout the sparse region

For d→infinity with d²/s→0, take the UNIQUE positive saddle t satisfying

    s = c sum_(j=1)^d j/(exp(t j)-1).

Let V=c sum j² exp(tj)/(exp(tj)-1)². Then s~K/t, V~K/t², and

    a_c(n,d) ~ 2 exp(ts) product_(j=1)^d (1-exp(-tj))^(-c) / sqrt(2pi V).

The optional mark has limiting probability 1/2. This provides a single exact saddle formula across the full lower-edge range d=o(sqrt(n)), including scales beyond the explicit expansion below. Fixed positive d instead uses the usual elementary weighted-simplex lattice sandwich and a_c ~2 s^(K-1)/((K-1)!(d!)^c).

## Second correction at d^5/n²=O(1)

For d→infinity, d^5/s² bounded, put tau=K/s (not the exact saddle). Then

    a_c(n,d) ~ 2 s^(K-1)/[(K-1)!(d!)^c]
                 exp( tau W/2 - tau² B/24 - tau² W²/(8K) ).

Equivalently, in the original n coordinates with u=K/n,

    a_c(n,d) ~ 2 n^(K-1)/[(K-1)!(d!)^c]
                 exp( -u W/2 - u² B/24 - u² W²/(8K) ).

At the first crossover d³/n→lambda, the correction to bare volume is exp(-c² lambda/4) (Gauss's result); at the NEXT crossover d^5/n²→gamma, the ratio to Gauss's first-corrected expression tends to

    exp(-13 c³ gamma/288).

The two terms at this second exponent have different origins: the quadratic term in log(1-e^-tj) and the Gaussian penalty for the off-center mean of the weighted geometrical mass. Ignoring either changes the leading relative constant.

## Proof

Use independent geometric variables for c copies of each weight j=1,...,d, with mass j times geometric count of ratio exp(-tj). Their total mass S has the displayed mean and variance. Since s/d²→infinity, saddle t d→0 (otherwise total mean O(d²)); hence s~K/t and V~K/t².

For clarity a uniform one-dimensional lattice local limit works both at the exact saddle and at tau, provided the target standardized displacement is bounded. On each summand the characteristic factor modulus is

    (1+4 exp(-tj) sin²(j phi/2)/(1-exp(-tj))²)^(-1/2).

On |phi|<=1/d this is bounded by (1+C(phi/t)²)^(-1/2) for absolute C>0 uniformly, since td→0 and sin(j phi/2) is comparable to j phi. Multiply K factors and scale phi by t/sqrt(K); the resulting bound (1+C z²/K)^(-K/2) gives dominated Gaussian tails (for K sufficiently large, bound by any fixed small-K integrable power). On 1/d<=|phi|<=pi the geometric sum has a uniform modulus strictly below d as a fraction of d (use the compact scaled range d phi in [1,10] and then the bound 1/|sin(phi/2)|); a positive fraction of j<=d therefore have sin²(j phi/2) bounded below. Their factors are O(td), so the whole integral outside is O((C td)^(eta d)), negligible relative to t/sqrt(K) even if t is extremely small. On the central scale, each weighted geometric has third absolute centered moment O(t^-3); summing K and scaling gives O(K^-1/2) in the Taylor remainder. Its centered characteristic function converges to the standard Gaussian. Fourier inversion yields, uniformly on bounded standardized targets, probability ~exp(-z²/2)/sqrt(2pi V). Shift the target by d+1: it changes z by O(dt/sqrt(K))=o(1), while q^(d+1)→1; hence optional mark weight tends to half and contributes factor 2.

For the critical expansion use tau=K/s. Since tau d→0, uniformly

    log product(1-exp(-tau j))^(-c)
       = -K log tau - c log(d!) + tau W/2 - tau² B/24
         + O(tau^4 c sum j^4).
    E S = K/tau - W/2 + tau B/12 + O(tau³ c sum j^4).
    Var S ~ K/tau².

The log remainder is O(d^9/s^4)=o(1) when d^5/s²=O(1). The target's standardized displacement is tau W/(2sqrt(K))+o(1), bounded in this regime: the tau B/12 correction in the mean is smaller by O(tau d), and the variance correction is relative o(1). The local limit thus contributes exp(-tau² W²/(8K)). Combine with q^-s=exp(K), multiply optional weight 2 and apply Stirling to (K-1)!=Gamma(K). This gives the exact first displayed expansion. For the n form, put s=n-W. The second-order contribution from (K-1)log(s/n) cancels the second-order expansion of +K W/(2s); all third-order terms are O(d^7/n³)=o(1), while W/n=o(1). The remaining two terms can use u=K/n with o(1) error. Since B~c d³/3 and W~c d²/2, their combined coefficient of c³d^5/n² is 1/72+1/32=13/288.

Fixed d proof: remove a weight-one variable, then count integer points of the other weighted coordinates in a simplex of bound s. Cover each nonnegative lattice point with the positively adjacent unit cube. The enclosing continuous volumes use s and s+sum(other weights), whose ratio tends one; the volume gives s^(K-1)/((K-1)!(d!)^c). The optional shift by d+1 has ratio tending one. This is separate from d→infinity.

## Integer checks

BigInt restricted-color coefficients for c=4,5, d=8,16,24,32, s=round(3d^(5/2)); no simulation or fitting. At c=4,d=32,s=17378, the exact log ratio to bare residual volume is 7.29459846, first correction 7.77811025, second term -0.33976579. At c=5,d=32 it is 11.33820428, first 12.15329727, second -0.66360506. Finite errors decrease along these samples; the proof, not extrapolation, establishes the limits.

```js
function logBig(x){let s=x.toString();return Math.log(Number(s.slice(0,15)))+(s.length-Math.min(s.length,15))*Math.log(10)}
function logfact(n){let v=0;for(let j=2;j<=n;j++)v+=Math.log(j);return v}
function row(c,d,s){let A=Array(s+1).fill(0n);A[0]=1n;for(let k=1;k<=d;k++)for(let i=0;i<c;i++)for(let m=k;m<=s;m++)A[m]+=A[m-k];let count=A[s]+(s>=d+1?A[s-d-1]:0n),K=c*d,eps=K/s,delta=c*d*(d+1)/2,B=c*d*(d+1)*(2*d+1)/6;let logmain=Math.log(2)+(K-1)*Math.log(s)-c*logfact(d)-logfact(K-1);let first=eps*delta/2,second=-(eps**2)*B/24-(eps**2)*delta**2/(8*K);return {c,d,s,logRatio:logBig(count)-logmain,first,second,err1:logBig(count)-logmain-first,err2:logBig(count)-logmain-first-second,mark:Number(A[s-d-1])/Number(count)}}
for(let c of [4,5])for(let d of [8,16,24,32]){let s=Math.round(d**2.5*3);text(row(c,d,s));}
```

## Three archive transfers

- [Gauss logarithmic-dimension bonus-simplex staircase](https://github.com/eliottcassidy2000/math/blob/ba0e6dec50d9ae9275d6c32f05bcf16974b8d5ea/research/gauss-gilbreath-bonus-simplex-log-dimension-lattice.md): the leading continuous objective misses a discrete boundary displacement. Here a growing-dimensional simplex volume misses two different half-boundary and mass-shift corrections. These are separate lattice problems.
- [June S3 non-spectral packing dimension as partition function](https://github.com/eliottcassidy2000/math/blob/ba0e6dec50d9ae9275d6c32f05bcf16974b8d5ea/07-reflections/the-non-spectral-dimension-of-H-is-a-partition-function.md) explicitly corrects the distinction between scalar H and marked packing vector. Likewise cT_d, d and a_c(n,d) keep different information; the count is not A000568.
- [Gilbreath midpoint positive-gap lift](https://github.com/eliottcassidy2000/math/blob/ba0e6dec50d9ae9275d6c32f05bcf16974b8d5ea/research/gilbreath-midpoint-positive-gap-lift-and-affine-prime-template.md) isolates a first binomial correction which cancels at its marked midpoint without changing the span. Here changing from residual s to total n cancels the mixed second-order staircase expansion; the true surviving correction is the local quadratic plus conditioning penalty.

The middle interior entropy, central Gaussian, sparse-length saddle, and near-packed Gumbel edge are now distinct asymptotics for a marked bank ensemble. None is a conjectural prime or unmarked tournament enumeration.
