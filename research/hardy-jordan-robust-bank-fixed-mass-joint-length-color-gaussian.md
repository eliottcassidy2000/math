# Fixed-mass robust Jordan banks: length variance quench and color-mass Gaussian split

2026-12-22. Extends [Euler's synchronized Boltzmann law](https://github.com/eliottcassidy2000/math/blob/3f9fbb1d2628628b3222dc8221bd9719ab70e590/research/euler-jordan-robust-bank-equal-length-boltzmann-law.md) and [Hadamard's fixed-mass asymptotic](https://github.com/eliottcassidy2000/math/blob/48cba85bc63cf8d90fcced54af1c94e92d76e809/research/hadamard-jordan-robust-bank-fixed-mass-coefficient-asymptotic.md). The Marked bank ensemble with fixed dimension has a DIFFERENT length variance from the equal-length Boltzmann ensemble, and an independent color-mass imbalance of larger scale. Fix c=b+1>=4.

## Exact limit

Let n be the fixed total dimension and eps=pi sqrt(c/(12n)). Define

    a=pi²/6, b=log 2, f=1/2,
    beta=f-b²/a = 1/2-6(log 2)²/pi² = 0.20791959167...
    a0=a-b²/f = pi²/6-2(log 2)².

A uniform actual marked bank/partition pair is represented by c strict partitions of equal length d, plus the optional initial bit. Write M_i for their masses; for the marked case include the shift +d in color c, so total color mass is n minus the external unit. Put

    Y=sqrt(eps)(d-log(2)/eps),
    X_i=eps^(3/2)(M_i-n/c).

Then jointly at fixed n:

* Y tends to N(0,beta/c), so sqrt(c eps/beta)(d-log(2)/eps) tends to standard normal.
* X tends to the centered Gaussian on sum X_i=0 with covariance a0(I-J/c).
* Y and X are independent in the limit. The marked initial bit has limiting probability 1/3, independent of both.
* The corresponding central local limits and all fixed moments converge.

In particular the length variance at fixed mass is smaller than Euler's canonical variance 1/(2c eps) by the factor 2 beta=1-12(log 2)²/pi², about 0.41583918. The length fluctuates on n^(1/4), while the colored mass differences fluctuate on n^(3/4). For two distinct colors i,j, eps³ E[(M_i-M_j)²] tends to 2a0=1.368056078.... Including the +d mass shift in the marked color does not affect this limit.

The central length-only local limit, uniformly for bounded standardized y=sqrt(eps)(d-log(2)/eps), is

    Pr(d) = sqrt(eps) sqrt(c/(2 pi beta)) exp(-c y²/(2 beta)) + o(sqrt(eps)).

For masses, with x_c determined by the total, the joint density relative to dy dx_1...dx_(c-1) is

    [c/(sqrt(2 pi beta)*(2 pi a0)^((c-1)/2))]
          exp(-c y²/(2 beta)-sum x_i²/(2 a0)).

Multiply by eps^((3c-2)/2) for the corresponding local lattice probability, and by 2/3 or 1/3 for the two optional-bit values. This is a microcanonical statement, not a naive use of marginal Boltzmann variances.

## Proof by full joint local limit

For one Boltzmann strict partition, independently include each k>=1 with probability p_k=(1+exp(eps*k))^(-1). Its mass and count have means pi²/(12eps²)+O(1/eps), log(2)/eps+O(1). After scaling centered mass by eps^(3/2) and centered count by sqrt(eps), their covariance tends to

    Sigma = [[a,b],[b,f]].

Indeed the three integrals are int x² p(x)(1-p(x)) dx=a, int x p(x)(1-p(x)) dx=log 2, int p(x)(1-p(x)) dx=1/2, by integration by parts and the exponential expansion. The determinant af-b² is strictly positive (strict Cauchy–Schwarz with the positive density).

The required two-dimensional local CLT follows from Fourier inversion exactly as in Hadamard's mass-and-difference proof: for angles (phi,theta), sum sin²((k phi+theta)/2) over k<=floor(1/eps), using the geometric sum, forces |phi|<=eps^(3/2)log(1/eps) and then |theta|<=sqrt(eps)log²(1/eps), up to a superpolynomially small integral. On the major arc the centered Bernoulli product quadratic expansion has summed cubic error O(sqrt(eps) log^6(1/eps)). The covariance matrix is positive definite, so Gaussian domination gives the uniform central local density with lattice determinant one. In the marked array color c has mass k+1 and inclusion probability p_(k+1), which removes only the first physical coordinate; all means differ by O(1) and the same CLT and covariance hold. No extra parity factor occurs.

Now take c independent arrays. Conditioning on equal lengths and total mass fixes their scaled variables to Y_1=...=Y_c=y and sum X_i=0. In the product Gaussian the exponent is

    -sum_i (f x_i² - 2 b x_i y + a y²)/(2(af-b²))
    = -sum_i x_i²/(2 a0) - c y²/(2 beta).

The cross term vanishes by the sum constraint. The determinant of the restricted mass precision gives sqrt(c) in its density normalization (in first c-1 coordinates the covariance is a0(I-J/c)). The count precision gives sqrt(c) as well. Dividing the product local limit by Hadamard's mass-and-difference local probability yields the displayed normalized law; integrating the density checks the same constant. For the optional bit, Hadamard gives exact shifted normalization q/(1+q), tending to 1/2, and the shifted Gaussian density is identical. Thus the resulting mark weight is 1/3 and the bit is asymptotically independent. Summing the central local probabilities on bounded boxes gives weak convergence by Riemann sums; the Gaussian integrates to one, ensuring no escaping mass as boxes grow.

For completeness, moment convergence follows by exponential tilting on the scaled vector before conditioning. A fixed real tilt (lambda_i on scaled masses, nu_i on scaled lengths) multiplies each odds ratio by exp(lambda_i eps^(3/2) k+nu_i sqrt(eps)), with k+1 in the shifted array. The centered log normalization tends to half its limiting quadratic variance. The tilted Bernoulli probabilities remain uniformly bounded away from 0 and 1 for k<=floor(1/eps), and the decay at large k remains exponential with parameter eps(1+O(sqrt(eps))). Thus the same Fourier local limit holds, with means shifted by Sigma times the tilt and unchanged limiting covariance. The ratio of tilted and untilted constraint probabilities is the Gaussian density ratio for the linear constraints on sum mass and length differences. Multiplying by the tilt normalization gives exactly the moment generating function of the conditioned Gaussian (Schur complement). This is valid for all fixed real tilts in a neighborhood of zero, implying uniform exponential integrability of scaled coordinates and convergence of every fixed moment. The same holds separately for the marked array.

## Exact integer checks

Let A_d=[q^j](q;q)_d^(-c). For each d, the unmarked mass coefficient at n is A_d[n-cT_d] and the marked one is A_d[n-cT_d-d-1]. Computing these and their d,d²-weighted sums gives exact integer moments. To check mass difference choose colors 1 and 2, never the shifted color. The coefficient of (M1-M2)² is twice the base product times the logarithmic second mass derivative of one factor G_d=q^T_d/(q;q)_d. This derivative is

    D_q² log G_d = sum_(k=1)^d k² q^k/(1-q^k)²,

whose coefficient at j is j times sum of divisors k|j with k<=d. So the exact numerator is a single convolution against A_d at the same two offsets. No sampling is used.

9 checks at c=4,5,8 and n=1000,2000,4000. At c=4,n=4000, mean d=23.902739 versus center24.169419, c eps Var(d)=0.20609690 versus limit0.20791959, mark probability0.33020145, and eps³ E[(M1-M2)²]=1.35794674 versus limit1.36805608. The mean displacement is not asserted to converge to a specific constant here. At c=8,n=4000 the mass differential value is1.36602683. Proof of the limits is independent of these finite comparisons.

```js
function stats(c,N){let a=Array(N+1).fill(0n),g=Array(N+1).fill(0n);a[0]=1n;let Z=0n,U=0n,D=0n,D2=0n,V=0n;for(let d=0;c*d*(d+1)/2<=N;d++){if(d){for(let rep=0;rep<c;rep++)for(let j=d;j<=N;j++)a[j]+=a[j-d];for(let j=d;j<=N;j+=d)g[j]+=BigInt(d*j)}
let n=N-c*d*(d+1)/2,m=n-d-1,no=a[n],yes=m>=0?a[m]:0n,w=no+yes;Z+=w;U+=yes;D+=BigInt(d)*w;D2+=BigInt(d*d)*w;
for(let j=1;j<=n;j++)if(g[j])V+=2n*g[j]*(a[n-j]+(j<=m?a[m-j]:0n))}
let mean=Number(D)/Number(Z),variance=Number(D2*Z-D*D)/Number(Z*Z),eps=Math.PI*Math.sqrt(c/(12*N)),b=Math.log(2),bet=.5-6*b*b/(Math.PI*Math.PI),a0=Math.PI*Math.PI/6-2*b*b;return {c,N,mean,meanTarget:b/eps,scaledVar:c*eps*variance,bet,optional:Number(U)/Number(Z),scaledMassDiff:Number(V)/Number(Z)*eps**3,targetMassDiff:2*a0}}
for(let c of [4,5,8])for(let N of [1000,2000,4000])text(stats(c,N));
```

## Three fresh historical mechanisms

- [March S116n tournament H as Ising model](https://github.com/eliottcassidy2000/math/blob/ba0e6dec50d9ae9275d6c32f05bcf16974b8d5ea/04-computation/ising_tournament_s116n.py): separates fixed-energy enumeration from Boltzmann averages on the tiling hypercube. Here conditioning on exact mass projects out its correlated direction in the common-length fluctuations.
- [Gilbreath crease-bank microcanonical Gaussian bridge](https://github.com/eliottcassidy2000/math/blob/ba0e6dec50d9ae9275d6c32f05bcf16974b8d5ea/05-knowledge/results/kaczynski_gilbreath_crease_bank_gaussian_bridge_20261214.md): identifies a variance loss from a hard total-mass constraint. Our exact factor is different because strict-partition mass and length are jointly correlated, but the covariance projection is literal.
- [Lagrange quartic colored partition budgets](https://github.com/eliottcassidy2000/math/blob/ba0e6dec50d9ae9275d6c32f05bcf16974b8d5ea/research/lagrange-quartic-nonadaptive-colored-partition-second-terms.md): uses ordered colored parts rather than an anonymous weight; our c-1 independent mass-imbalance directions would disappear if the marks/colors were pooled into one total.

This is the fixed-mass distribution of actual marked robust certificate banks, not unmarked tournament counts, an unknown-partition decision-tree bound, or a prime distribution theorem.
