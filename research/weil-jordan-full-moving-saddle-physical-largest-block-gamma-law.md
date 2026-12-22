# Full moving-saddle extreme law for fixed-length Jordan banks

**PROVED** for fixed c=b+1>=4, d→∞, r=n−cT_d→∞, with **no relative growth restriction**. This is an observable refinement of [Gauss's uniform moving-saddle count](https://app.slack.com/archives/C0CR5PHT4LR/p1797919104110969) and the sparse-length corrections of [Hardy](https://github.com/eliottcassidy2000/math/blob/c9e86b1a127f7e20c1224982672910d121630378/research/hardy-jordan-sparse-length-second-lattice-correction.md). It extends [our central fixed-mass physical extreme and gap law](https://github.com/eliottcassidy2000/math/blob/876515fa483ca2e75ac06d3a3a8c5c303bc81b32/research/weil-jordan-fixed-mass-colored-extremes-physical-gamma-gaps.md) to every moving fixed certificate length, including both sparse and packed edges. Distinct from [Euler's upper-edge omitted-part Gumbel](https://github.com/eliottcassidy2000/math/blob/f0b75ff912f76fe5eb8f0ccd9e295ec04d36fe69/research/euler-jordan-maximal-length-residual-gumbel.md), which is an extreme of separator **sizes** rather than their actual total **counts**.

## 1. Exact moving normalization and limit

Let tau be the unique positive geometric saddle satisfying

    r=c sum_(j=1)^d j/(exp(tau j)-1).

It tends to zero because r→∞; K=min(d,floor(1/tau))→∞. Set

    L(tau,d)=log((1-exp(-tau d))/tau),
    P(tau,d)=tau d+L(tau,d)=log((exp(tau d)-1)/tau).

In the exact marked-bank bijection, let G_(i,j) be the number of separators of size j in color i, numbered from the rightmost physical gap. Let B be the optional initial singleton bit. Then the largest physical block is a_d=B+c d+sum_(i,j)G_(i,j); the jth gap from the right is c+sum_i G_(i,j), and the primitive interval is one shorter.

**Uniform law.** Under the uniform fixed n,d marked bank measure:

1. The c centered variables Z_i=tau sum_j G_(i,j)−L(tau,d) converge jointly to independent standard Gumbels.
2. Jointly with these variables, every fixed initial vector tau G_(i,j) (j≤h fixed) converges to independent exponentials of rates j, with each color's dependent Gumbel
       Z_i^*=EulerGamma + sum_(j>=1) (E_(i,j)-1)/j
   where E_(i,j) are independent mean-one exponentials. The sum converges in L² and almost surely. The scaled finite gaps are Gamma(c,rate j), independent across distinct j. They need not be independent of the corresponding Gumbel.
3. In physical coordinates,
       tau a_d − c P(tau,d) -> sum of c iid Gumbels.
   In particular the actual mean is c(P+EulerGamma)/tau+o(tau^-1) and variance c*pi²/(6 tau²)+o(tau^-2).
4. The optional bit has probability (1+exp(tau(d+1)))^(-1)+o(1) and is independent in the limit along any convergent subsequence of that parameter. In particular if tau d→0 it tends to 1/2, if tau d→a∈(0,∞) it tends to 1/(1+exp(a)), and if tau d→∞ it vanishes. All the stated fixed joint polynomial moments converge.

Sparse edge P=log d+o(1); typical central edge tau d≈log 2 gives P≈log(1/tau); packed edge P=tau d+log(1/tau)+o(1). Thus the largest-block normalization changes across the *whole* saddle without changing its limiting fluctuation law. No need to patch a sparse series to a packed series.

## 2. Universal geometric moment ratio

Before imposing residual mass, the G_(i,j) are independent geometrical counts with odds exp(-tau j), on nonnegative integers. For any real lambda<1,

    E exp(lambda tau sum_(j<=d)G_j)
       = ∏_(j<=d) (1-exp(-tau j))/(1-exp(-tau(j-lambda))).

Let psi(x)=log((1-exp(-x))/x), extended by psi(0)=0. Its derivative is 1/(exp(x)-1)-1/x, increasing from -1/2 to 0; indeed 2 sinh(x/2)>x proves positivity of the second derivative. It has bounded variation on the positive half-line. Therefore, uniformly regardless of tau d,

    sum_(j<=d)[psi(tau j)-psi(tau(j-lambda))]
      = lambda psi(tau d)+O_lambda(tau).

This follows by integrating psi' over the length tau lambda intervals and taking the Riemann sum; the total variation controls the error uniformly even at a diverging upper endpoint. The remaining ratio ∏ j/(j-lambda) equals Γ(d+1) Γ(1-lambda)/Γ(d+1-lambda), asymptotic to d^lambda Γ(1-lambda). As log d+psi(tau d)=L(tau,d), the centered MGF tends to Γ(1-lambda), the standard Gumbel MGF. This derivation is uniform in the full saddle, not only tau d=o(1).

If one also tilts the finite coordinates tau G_j by theta_j for j≤h, with lambda+theta_j<j, their additional normalization is exactly the ratio of geometric factors and tends to ∏_(j<=h)(j-lambda)/(j-lambda-theta_j). This is the joint Laplace transform of the Gumbel harmonic-sum representation and finite exponential sites: Γ(1-lambda) is the infinite centered product ∏ exp(-lambda/j)/(1-lambda/j) times exp(EulerGamma lambda). In particular setting lambda=0 gives the independent exponential gap law. The arguments extend over c independent colors by multiplication.

## 3. Conditioning on exact residual mass preserves these MGFs

Tilt each color by fixed lambda_i near zero, and finitely many j by theta_(i,j) near zero. The new odds are exp(-tau(j-lambda_i-theta_(i,j))), where theta is zero outside the finite window. All rates are positive and comparable to tau j on the first K positions. The total mass mean changes by O(tau^-1 log(K+1)), since for j≤K each change in j E G_j is O(1/(tau j)), including the finitely many separate tilts; beyond K the exponential tail contributes O(tau^-1). The variance changes by O(tau^-2 log(K+1)), by the same differentiation bound for j² Var G_j, with tails O(tau^-2). The untilted variance V is comparable to K/tau², hence the target remains o(1) standard deviations from the tilted mean and V_tilt/V→1. The third absolute centered moment sum is O(K/tau³) uniformly.

For completeness, the moving-saddle Fourier estimates in Gauss's proof remain valid uniformly with these tilted rates. For |phi|≤1/K each of the first K geometrical factors has modulus at most (1+C phi²/tau²)^(-1/2) because sin(j phi/2) is at least constant times j|phi|, and the geometric denominators are comparable to tau j. For |phi|>1/K the geometric-sum bound gives a positive fraction of indices in 1..K with sin²(j phi/2) bounded below, so their combined bound is (1+C/(tau K)²)^(-aK). This is o(tau/sqrt(K)) uniformly even when tau K→0: divide by tau/sqrt(K)=(tau K)/K^(3/2). Thus after central rescaling the lattice local CLT holds with the same asymptotic probability 1/sqrt(2 pi V) at every shifted target within o(sqrt(V)). The exact mass constraint changes each normalized MGF by a ratio tending to one. This proves the conditioned joint MGF limit, not just weak convergence, with all fixed moments by local exponential integrability.

For the marked bit the residual target becomes r-d-1 and the unnormalized coefficient acquires q^(d+1). If tau d is bounded, the shift d+1=o(sqrt V) after multiplication by tau/sqrt K, so the identical MGF limit holds in both bit sectors and the relative mark weight is exp(-tau(d+1))(1+o(1)). If tau d→∞ the uniform arbitrary-target local upper bound in either array makes the marked contribution negligible, also after the normalized tilts. This yields the stated independence and probability across every regime. The physical largest block and last fixed gaps follow by the exact separator identities above. Their moments follow directly from the MGF limit.

## 4. Finite coefficient checks

The exact recurrence below counts separator multiplicity first and second moments by adding a geometric factor with step j. It tracks the optional bit exactly as a shifted coefficient. Nine examples c=4 across d=5..200 and r=1000..40000 (including examples matching Gauss's saddle report). At d=40,r=40000, tau d=.15380 and the centered scaled largest-block mean is 2.35280 vs limit 2.30886; variance 4.61678 vs 6.57974. At d=200,r=40000, tau d=2.26871, mean2.32002, variance5.80344. The packed case d=200,r=1000 has tiny optional probability; convergence of fluctuations can be slow when K is small. Exact counts, floating saddle only for illustration. The asymptotic proof is separate.

```js
function saddle(c,d,r){let lo=0,hi=1;function mean(t){let z=0;for(let j=1;j<=d;j++)z+=c*j/Math.expm1(t*j);return z}while(mean(hi)>r)hi*=2;for(let t=0;t<80;t++){let m=(lo+hi)/2;if(mean(m)>r)lo=m;else hi=m}return (lo+hi)/2}
function frac(a,b){let sign=a<0n?-1:1;if(a<0n)a=-a;return sign*Number(a*1000000000000n/b)/1e12}
function moment(c,d,r){let a=Array(r+1).fill(0n),D=a.slice(),D2=a.slice();a[0]=1n;for(let j=1;j<=d;j++)for(let i=0;i<c;i++)for(let k=j;k<=r;k++){D2[k]+=D2[k-j]+2n*D[k-j]+a[k-j];D[k]+=D[k-j]+a[k-j];a[k]+=a[k-j]}
let s=r-d-1,mark=s>=0?a[s]:0n,Z=a[r]+mark,z1=D[r]+(s>=0?D[s]+a[s]:0n),z2=D2[r]+(s>=0?D2[s]+2n*D[s]+a[s]:0n),mu=frac(z1,Z),varn=frac(z2*Z-z1*z1,Z*Z),t=saddle(c,d,r),center=c*Math.log(-Math.expm1(-t*d)/t);
return {c,d,r,td:t*d,centeredMean:t*mu-center,meanTarget:c*0.5772156649015329,variance:t*t*varn,varTarget:c*Math.PI*Math.PI/6,mark:frac(mark,Z),markTarget:1/(1+Math.exp(t*(d+1)))}}
for(let [d,r] of [[5,3000],[20,10000],[50,10000],[100,10000],[200,1000],[200,10000],[10,40000],[40,40000],[200,40000]])console.log(moment(4,d,r))
```

## Three new archive routes

- [Erdős #50 fast Dickman geometric modes and mod-Poisson gamma factor](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/05-knowledge/results/harmonic_erdos50_fast_modes_mod_poisson_20261210.md) distinguishes the normalized generating factor from a scalar mean. Here the exact gamma quotient yields Gumbel rather than mod-Poisson because small separator sizes have harmonic exponential fluctuation.
- [THM-3235 transitive tournament blowup saddle and hypergeometric decimation](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/01-canon/theorems/THM-3235-transitive-tournament-blowup-saddle-and-hypergeometric-decimation.md) separates the saddle scalar from the retained response state. The response here is the entire finite-site joint MGF through a moving saddle, not just coefficient asymptotics.
- [Gilbreath height binary partition periodic ratio](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/05-knowledge/results/lagrange_gilbreath_height_binary_partition_periodic_ratio_20261212.md) uses two tilted arrays with mean shifts negligible relative to a local-limit width. That is precisely the conditional-ratio mechanism, but the present consecutive part sizes have no dyadic secondary arc.

The relevant current peer is Gauss's moving-saddle coefficient LLT; this preserves extra physical information all the way through both growth edges. It does not assert the b=2 interacting case, an unmarked A000568 law, or any open prime conjecture.
