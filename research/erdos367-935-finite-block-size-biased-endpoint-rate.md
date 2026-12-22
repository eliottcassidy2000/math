# Finite-block endpoint crossover for the size-biased powerful-part conversion tariff

22 December 2026. Extends [Shannon's prime-uniform limit and sharp double-exponential LIMIT tail](https://github.com/eliottcassidy2000/math/blob/1463a0f717e8732ef15851e72151e0100811547a/research/shannon-erdos367-935-size-biased-prime-uniform-limit-double-exponential-tail.md) to the finite-block upper endpoint, and independently connects it back to that tail. We use the [exact local histogram](https://github.com/eliottcassidy2000/math/blob/dc08ccfcce0d2d979d3737bede3416d38773f67a/research/nemenyi-erdos367-935-powerful-block-conversion-critical-moment-and-maximizer-density.md). The threshold here is in the STABLE range, not the fixed j=2 or j=3 regime. This is a distributional result for a size-biased CRT model, not a new extremal upper bound on #367 or #935.

## 1. Endpoint law

Let n=k−1, S_p=v_p(n!), s_i=v_p(i!(n−i)!), and choose any threshold j beyond all local histogram cutoffs. Under size bias by R_j, prime slots are independent. By the exact high-branch histogram, conditional on all high branches, the pth local exponent is j+s_i−h where 1<=h<=s_i, and the pair (i,h) has probability proportional to p^s_i. Hence the maximal possible logarithm is
  B_n=j*theta(n)+log(n!)−theta(n).
Put D_n=(B_n−log R_j)/n, the nonnegative deficit from the literal maximum. We prove, for fixed lambda>0,
  (log n/n) log E_size-biased exp(−lambda*n*D_n/log n) -> F(lambda)
where
  F(lambda)=sum_(a>=1) 1/[a(a+1)] log[(1−exp(−lambda*a))/(a(1−exp(−lambda)))].
Convergence is uniform on any compact positive lambda interval. In particular for every fixed d>0,
  −(log n/n) log Pr_size-biased(D_n<=d) -> I(d)
where I(d)=sup_(lambda>=0) [−lambda*d−F(lambda)].
At d=0 the rate is exactly I(0)=sum_(a>=1) log(a)/[a(a+1)]. Moreover
  I(d) ~ pi*exp(−2d−2) as d->infinity.
This is a finite-block endpoint regime (distance d*n from the maximum), at speed n/log n. The limit-law tail alone does not give this conclusion.

## 2. Proof of the moving prime-bin transform

First condition on every high branch, as in Shannon's proof (probability 1−O(log n/n)). Under that condition the local deficit in exponent units is S_p−s_i+h−1. Its Laplace factor at lambda_p=lambda*log p/log n is exactly
  (sum_i p^(s_i−S_p) exp(−lambda_p*(S_p−s_i)) * (1−exp(−lambda_p*s_i))/(1−exp(−lambda_p)))
  / (sum_i s_i p^(s_i−S_p)),
where s_i=0 contributes zero. Each factor is at most one and at least 1/[(n+1)S_p], since the endpoint i=0,h=1 is one of the possibilities. Thus its logarithm lies between −O(log n) and zero, uniformly in lambda. The same lower bound holds for the probability of the local exact maximum.

For a polylog cutoff A=(log n)^4 the primes p<=n/A contribute o(n/log n), even by counting integers. For p>n/A, write n=ap+b; p²>n, a<=A. By Kummer the only possibilities are s_i=a and a−1, with N0=(a+1)(b+1) slots of s_i=a and N1=n+1−N0 of a−1. The high-branch probability of the latter is <=N1/(pN0)=O(1/(b+1)). Discard strips b<n^(1/3): summing over a<=A there are at most O(n^(1/3) log A+A) integer sites, so the crude logarithm bound makes them negligible at our scale. On the remaining sites, replacing the conditional law by the uniform distribution h=1,...,a at s_i=a changes the Laplace factor relatively by O(A/n^(1/3)), uniformly over lambda in a fixed positive compact interval (the uniform factor is >=1/a and the discarded probability is O(n^(-1/3))). Since lambda_p=lambda+o(1) uniformly, the log of its factor tends uniformly to
  f_a(lambda)=log[(1−exp(−lambda*a))/(a(1−exp(−lambda)))].
Indeed the derivative in lambda is bounded on a compact positive interval independently of a, using the truncated geometric mean. For the event of the exact maximum analogous replacement gives log factor −log a+o(1).

For each fixed a, the prime number theorem gives bin weight n/[a(a+1)log n]. To pass to all bins use |f_a(lambda)|<=log a, and dyadic grouping of a>=B with p∼n/a: the upper PNT bound pi(x)≪x/log x shows their total magnitude is O((n/log n)(1+log B)/B), uniformly up to the polylog cutoff. Let B grow after n. This proves the limit F, and the analogous exact-max rate. The resulting transform is a genuine count of short discrete uniform lanes, not their continuous approximation.

Finally remove the conditioning. In the stable j range the low local exponent is <= the least high exponent (increase the threshold cutoff to j>=max S_p+1 if necessary; the original stable histogram cutoff already permits this), so every mixed-high/low sample is stochastically dominated coordinatewise in log R by the all-high conditional law. Coupling uses independence across primes in the histogram. Thus both the Laplace factor for D_n and the lower tail Pr(D_n<=d) lie between the all-high conditional value times Pr(all high) and the all-high conditional value. That probability tends to one. The scaled logarithmic limits are unchanged, for arbitrarily growing j in this stable range.

## 3. Exact endpoint large-deviation rate

The series F is continuous at zero with F(0)=0 by |f_a|<=log a and dominated convergence. For lambda>0 it is smooth with derivative increasing strictly from −infinity to 0: the derivative of each term is minus the mean of a truncated geometric law on {0,...,a−1}, variance is strictly positive for a>=2, and as lambda↓0 the mean tends to (a−1)/2, whose harmonic weighted sum diverges. The derivative and second derivative converge normally on compact positive lambda intervals because the corresponding geometric tails are uniformly bounded. Thus for d>0 there is a unique lambda_d>0 at F'(lambda_d)=−d.

The exponential Markov bound gives the lower bound on the negative log probability. For the converse tilt by lambda_(d−epsilon)>0, where 0<epsilon<d. The tilted law concentrates in (d−2epsilon,d) by comparing its mgf at lambda_(d−epsilon)±small fixed shifts and using differentiability of F; each deviation gets a strictly negative exponent at speed n/log n. Untilt this interval, then send epsilon to zero to prove equality with I(d). For d=0 use the exact maximum atom computation in section 2, giving I(0)=−lim_(lambda→∞)F(lambda).

## 4. The pi connection is an exact edge match

Write h(v)=log((1−exp(−v))/v). Then
 F(lambda)=sum_a h(lambda*a)/[a(a+1)]−h(lambda).
For small lambda split off −lambda*a/2 on a<=1/lambda. This term sums to
 (lambda/2)log lambda−(lambda/2)(gamma−1)+o(lambda).
For the residual quotient by lambda, the Riemann sum with weight 1/[a(a+1)] tends to
 integral_(0)^infty [h(v)+(v/2)1_(v<=1)] dv/v².
To justify, the numerator is O(v²) near zero and O(1+log v) at infinity; bound the small and large tails respectively by O(epsilon) and O((1+log M)/M). This is EXACTLY Shannon's integral I=(gamma−log(2*pi)−1)/2, since h(v)=log(sinh(v/2)/(v/2))−v/2. Finally −h(lambda)=lambda/2+O(lambda²). Thus
  F(lambda)=(lambda/2)(log lambda+1−log(2*pi))+o(lambda).
Convexity gives the corresponding derivative asymptotic (apply secants at (1±eta)lambda then eta→0), so lambda_d ~ 2*pi*exp(−2d−2) and I(d)~lambda_d/2. This matches Shannon's limit tail at x≈(log n)/2−1−d: pi*exp(2x)/(2x) ≈ (n/log n)*pi*exp(−2d−2) for fixed large d, as successive limits. No uniform interchange of n and d is claimed from this matching calculation. It ties the continuous prime uniform limit to the finite lattice endpoint, with the same constant determined by the Mellin integral.

## 5. Moderate deviations in the intermediate regime

For completeness there is also a uniform moving-tail result before the endpoint. Let x_n→infinity with exp(2x_n)=o(n), and Y_n=(log R_j−j theta(n)−(log(n!)−theta(n))/2)/n, as in Shannon. Then on the original size-biased law
  −log Pr(Y_n>=x_n) ~ pi*exp(2x_n)/(2x_n).
Indeed put t∼pi*exp(2x_n)/x_n. For t→infinity, t log n=o(n) under that hypothesis. For p<=M t log t, couple the conditional centered discrete uniform lane to a centered continuous uniform of width w_p=log p/(p−1) using a common U∼Unif[0,1]. Kummer's uniform bound S_p−s_i=O(log n/log p), Legendre's digit-sum bound |S_p−n/(p−1)|=O(log n/log p), and the rounding error one give deterministic local discrepancy O(log n/n); subtracting the conditional mean changes it by at most the same order. Sum over these small primes: O(pi(Mt log t) log n/n)=o(1) for fixed M by the PNT and t log n=o(n). Hence their log mgfs differ by o(t). The centered remaining finite and infinite prime tails both have log mgf bounded by O(t² sum_(p>Mt log t)w_p²)=O(t/M) by Hoeffding; send M to infinity. The difference between Shannon's deterministic center and the conditional center is o(1) on the Y_n scale (his Kummer-slot estimate). Therefore the finite conditional cumulant is
 K_n(t)=(t/2)(log t+log log t−log(2*pi)−1)+o(t)
uniformly along every such sequence, also at any fixed multiples of t. The same Chernoff and two-sided tilted concentration proof used for the limit now applies to moving x_n, since the required multipliers still meet t log n=o(n). Remove conditioning by the stochastic sandwich in section 2. This proves a genuinely uniform range for the finite-block law, rather than extrapolating an infinite-distribution asymptotic.

## Historical cross-connections

* [July van der Corput clean-tail coupling audit](https://github.com/eliottcassidy2000/math/commit/06c3b6a5ab76114021cc6949c859e2867dba9fa7) separates the resonance-sensitive named offsets from a controlled far tail. Here the prime-bin cut keeps the true discrete lattice where it matters.
* [June stranger-decoupling THM-518](https://github.com/eliottcassidy2000/math/blob/1a2edc97becdd4285f12fb2b29e9ec3ac62ab518/01-canon/theorems/THM-518-stranger-decoupling-and-the-bedert-two-route-diagnosis.md) warns that an independent infinite limit need not control the nearest finite resonant objects. Our endpoint theorem controls the finite objects explicitly, but only this genuine CRT model.
* [July high-tail Bonferroni identity in Lean](https://github.com/eliottcassidy2000/math/blob/a0b27c78172ee4ae08da3e8734baba8a5a24c723/04-computation/lean/TournamentH7/TournamentH7/LRCHighTailIdentity.lean) identifies truncation error on the marked high-coverage region; here dropping rare nonhigh branches is justified by an actual monotone stochastic sandwich, not just total variation.

## Numerical check

This computes the exact conditional finite-block Laplace factor with integer Kummer valuations (floating arithmetic only for probabilities), and compares to the limiting series, with a simple integral tail correction. The slow convergence, especially at lambda=3, is visible; none of the estimates above rests on fitting it.
```js
function primes(n){let S=new Uint8Array(n+1),out=[];for(let p=2;p<=n;p++)if(!S[p]){out.push(p);for(let k=p*p;k<=n;k+=p)S[k]=1}return out}
function exact(n,ls){let P=primes(n),out=ls.map(()=>0);for(let p of P){let S=0;for(let q=p;q<=n;q*=p)S+=Math.floor(n/q);
 let b=0,den=0,nums=ls.map(()=>0),lp=ls.map(l=>l*Math.log(p)/Math.log(n));function vp(k){let e=0;while(k&&k%p===0){e++;k/=p}return e}
 for(let i=0;i<=n;i++){let s=S-b,w=Math.pow(p,-b);if(s>0){den+=s*w;for(let j=0;j<ls.length;j++){let l=lp[j];nums[j]+=w*Math.exp(-l*b)*(-Math.expm1(-l*s))/(-Math.expm1(-l));}}if(i<n)b+=vp(n-i)-vp(i+1)}
 for(let j=0;j<ls.length;j++)out[j]+=Math.log(nums[j]/den)
 }return out.map(v=>v*Math.log(n)/n)}
function limit(l,N=100000){let x=0;for(let a=1;a<=N;a++)x+=Math.log((-Math.expm1(-l*a))/(a*(-Math.expm1(-l))))/(a*(a+1));return x-(Math.log(N)+1+Math.log(-Math.expm1(-l)))/N}
let ls=[0.1,1,3],Ns=[200,1000,5000,10000];console.log({ls,Ns,rows:Ns.map(n=>exact(n,ls)),limit:ls.map(l=>limit(l))});
```
