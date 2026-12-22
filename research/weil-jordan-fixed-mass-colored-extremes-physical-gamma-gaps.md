# Fixed-mass Jordan banks: colored extremal point processes and physical top-gap Gamma laws

**PROVED** for the independent separator-color model c=b+1>=4, fixed c, under the exact uniform distribution on marked optimal b-fold rank banks of dimension n. This extends the [disjoint primitive certificate decomposition](https://github.com/eliottcassidy2000/math/blob/99c4146838e1f95ef1bc7e778d51b72cf8c7a63e/research/weil-jordan-disjoint-primitive-certificate-factorization.md), [Hadamard's colored-bank bijection](https://github.com/eliottcassidy2000/math/blob/8eb098afc4e9b376503362e8522b8503ec0d3707/research/hadamard-jordan-optimal-robust-bank-colored-partition-bijection.md), [fixed-mass local limit](https://github.com/eliottcassidy2000/math/blob/48cba85bc63cf8d90fcced54af1c94e92d76e809/research/hadamard-jordan-robust-bank-fixed-mass-coefficient-asymptotic.md), and [Hardy's joint Gaussian/MGF](https://github.com/eliottcassidy2000/math/blob/10dfa7d18e5489a798afcb136e4c9853b3fccd52/research/hardy-jordan-robust-bank-fixed-mass-joint-length-color-gaussian.md). It concerns the *central fixed total-mass ensemble*, unlike [Neményi's near-packed fixed-length edge](https://github.com/eliottcassidy2000/math/blob/ba3be74382afc04c280e6adfc69de69c563f8370/research/nemenyi-jordan-near-packed-bank-gumbel-colored-extremes.md).

## 1. The named extremal processes

Set eps=pi sqrt(c/(12n)), L=log(1/eps). Let X_(i,k) indicate the strict partition part k in color i under the colored bijection. Define the centered high-part point process in each color
    Xi_i = sum_k X_(i,k) delta_(eps*k-L).
The optional bit is treated by shifting the physical mass coordinates of its designated color by one, with no effect on these asymptotic locations. Jointly under the uniform fixed total-mass and equal-length law, the c point processes converge to independent Poisson point processes Xi_i^* with intensity e^(-x) dx, on every interval bounded below. They are independent of the optional bit (limiting Bernoulli 1/3) and the entire centered length/color-mass Gaussian in Hardy's theorem, including its fixed-mass variance reduction. This is not just a limit law for the maximum.

There is a useful geometric translation. If the optional bit is B=0 or 1 and the d increasing nontrivial physical block lengths are a_1<...<a_d, let u_(i,j) be the j-th colored separator count in gap i. The corresponding strict partitions have increasing parts
    ell_(i,j)=i+sum_{k<=i}u_(k,j).
Then exactly
    a_i = B + sum_j ell_(i,j).
The optional singleton itself is not one of these d blocks. This named equality follows from the mass weight d-i+1 of a separator unit; never replace the colored vector by an anonymous part size.

Write Y_(j,1)>Y_(j,2)>... for descending points of Xi_j^*. For any fixed positive h, jointly
    eps*a_(d-h+1) - c L -> sum_j Y_(j,h).
In particular the largest physical Jordan block (length a_d) has
    eps*a_d - c L -> sum of c independent standard Gumbels.
It is emphatically not a single Gumbel. With all fixed moments, its expectation is c(L+EulerGamma)/eps+o(1/eps), and its variance is c*pi²/(6 eps²)+o(eps^-2).

The last h successive physical gap widths, between distinct nontrivial blocks, satisfy
    eps*(a_(d-j+1)-a_(d-j)) -> Gamma(shape=c,rate=j), j=1,...,h,
and these h limits are mutually independent and independent of the Gaussian length/color-mass variables. They need not be independent of the largest block. The corresponding primitive interval widths differ by one and have identical scaled limits. Hence at the one-lie, four-color rung, the outermost primitive width is Gamma(4,1), rather than Gumbel. These are actual top-position gaps, not extrema of the gaps over all ranks.

## 2. Conditioning leaves the whole high tail asymptotically untouched

In the unmarked canonical array, X_(i,k) are independent Bernoulli with p_k=1/(1+e^(eps*k)). Above any fixed centered level a, p_k~eps e^(-x_k) uniformly on compacts. The independent Laplace products and the Riemann sum immediately give the point-process limit with the stated intensity; upper tail expected count is O(e^(-A)) above level A. This holds also for the marked array where one color physically omits its first size.

Fix a real a and split each independent array at k0=ceil((L+a)/eps), into independent lower bulk and extreme-tail coordinates. The tail has O(1) expected count and O(eps^-1 L) expected mass. Consequently its *entire* shift of the scaled constraint coordinates (eps^(3/2) total mass, sqrt(eps) length differences) tends to zero in probability. Its shifts of every Gaussian observable in Hardy's theorem likewise tend to zero. The bulk retains all k<=floor(1/eps) for small eps. The Fourier minor-arc argument in Hadamard's proof therefore applies verbatim to the bulk. Removed tail covariance is o(1) after scaling: normalized count variance O(eps), mass variance O(eps L²), cross at most their geometric mean. The same local Gaussian limit and lattice determinant hold.

Writing C for the exact constraints S=n and D=0 (or S'=n-1,D=0 for the mark), the conditional density ratio of the entire tail T to its independent law is
    Pr_bulk(C - T)/Pr_full(C).
The uniform Fourier upper bound for arbitrary bulk lattice targets is O(eps^((c+2)/2)); the full target probability is asymptotically a positive constant times this quantity. Thus the density ratio is bounded uniformly, and by the central local limit tends to 1 in probability under the tail law. Bounded convergence yields L1 distance tending to zero: **the distribution of the full named tail changes by o(1) in total variation under exact mass/equal-length conditioning**, before passing from its discrete grid to Poisson. This avoids claiming TV between discrete point positions and continuous Poisson positions.

The argument also works after any fixed real exponential tilt of Hardy's scaled Gaussian vector: at k near (L+a)/eps the odds change by exp(O(sqrt(eps)L))=1+o(1), and the tail moments at scale eps^(-1)L remain valid under the tilted array. The shifted bulk means are exactly those from the established Gaussian MGF proof. Therefore the ratio for tilted tail Laplace functionals converges to the same Poisson functional times the corresponding conditioned Gaussian MGF. This proves joint independence, strong enough to transfer the bulk moments already established. Apply separately to the two optional-bit arrays, whose exact relative normalization q/(1+q) tends to 1/2. Both have identical tail and Gaussian limits, so the mixture has the stated independent bit.

## 3. Joint top ranks and moments

For a Poisson process of intensity e^(-x)dx, map x to e^(-x). Its descending points become increasing arrival times T_j of a unit-rate homogeneous Poisson process. For any finite h, the ratios T_j/T_(j+1), 1<=j<=h, are independent Beta(j,1): conditional on T_(h+1), the previous arrival times are ordered uniform points in its interval, and successive ratio transformations yield the product density (or use recursively that the first j points are uniform given the next arrival). Therefore Y_j−Y_(j+1)=−log(T_j/T_(j+1)) are independent exponentials of rates j. Summing the c corresponding independent exponential gaps gives the Gamma laws. The sum-of-Gumbels law follows because Pr(Y_1<=x)=exp(−exp(−x)). The exact colored representation above transfers these named coordinate limits to actual physical block sizes and gap widths.

For moments, the same uniform constraint-density upper bound applies to any variable tail cutoff retaining the first floor(1/eps) physical indices. For x>=0 the centered uppermost point exceeds x with probability <=C e^(-x) under conditioning, by the tail count union bound. A fixed hth largest point lies below −x only if the corresponding tail above −x contains at most h−1 points. While cutoff >=1/eps, the expected independent count is at least c0 e^x; exponential Markov for exp(−count) gives <=C_h exp(−c1 e^x). If cutoff falls below 1/eps, bound the event at threshold 1/eps, getting exp(−c2/eps); all centered points below are bounded below by −L (define a missing hth part as zero). This yields uniformly integrable every fixed power of the top points, and even exponential moments with positive parameter <1 and any fixed negative parameter. It implies moment convergence of their finite sums and differences. In particular standard Gumbel mean EulerGamma and variance pi²/6 give the stated largest-block moments. The proof also covers optional shifted coordinates.

## 4. Finite exact illustrations

For c=4,5 and dimensions 500,1000,2000,4000 the following exact coefficient calculation checks three threshold values for the maximum over all colors and one outer width threshold. It uses q-binomial factors for bounded strict-part maxima, so the count at given d is [q^(n−cT_d)] ([Lcap choose d]_q)^c (plus optional shift d+1). For the final physical interval, replace (1-q)^(-c) by the bounded sum of its binomial coefficients, keeping factors for weights 2..d. These are exact integers, not samples. At c=4,n=4000 and x=1.5, probability all centered color maxima <=x is 0.3973349345 vs limit 0.4096219407; at x=0.5 it is 0.0633965963 vs 0.0883788458. The centered left tail converges more slowly. For the outer width at c=4,n=4000, Pr(eps*w_last<=4)=0.552301971 vs Gamma(4,1) probability0.5665298796. At c=5,n=4000, threshold5 yields 0.5379241482 vs 0.5595067149. The discretized comparisons are illustrative, not uniform error estimates.

```js
function count(c,N,L=null){let a=Array(N+1).fill(0n);a[0]=1n;let sum=1n*(N<=1?1n:0n),mark=0n;sum=0n;for(let d=0;c*d*(d+1)/2<=N&&(L===null||d<=L);d++){if(d){for(let j=0;j<c;j++){for(let k=d;k<=N;k++)a[k]+=a[k-d];if(L!==null){let v=L-d+1;for(let k=N;k>=v;k--)a[k]-=a[k-v]}}}let n=N-c*d*(d+1)/2,m=n-d-1;sum+=a[n]+(m>=0?a[m]:0n);if(m>=0)mark+=a[m]}return [sum,mark]}
function gap(c,N,M){let a=Array(N+1).fill(0n);a[0]=1n;let total=0n,u=0n;let coef=[1n];for(let i=1;i<=M;i++)coef.push(coef.at(-1)*BigInt(c+i-1)/BigInt(i));for(let d=1;c*d*(d+1)/2<=N;d++){if(d>1)for(let j=0;j<c;j++)for(let k=d;k<=N;k++)a[k]+=a[k-d];let n=N-c*d*(d+1)/2,m=n-d-1;for(let i=0;i<=Math.min(M,n);i++){total+=coef[i]*(a[n-i]+(i<=m?a[m-i]:0n));if(i<=m)u+=coef[i]*a[m-i]}}return [total,u]}
function gamma(c,x){let t=1,s=1;for(let k=1;k<c;k++){t*=x/k;s+=t}return 1-Math.exp(-x)*s}
function rat(a,b){return Number(a*10000000000n/b)/1e10}
let rows=[];for(let c of [4,5])for(let N of [500,1000,2000,4000]){let [tot]=count(c,N),eps=Math.PI*Math.sqrt(c/(12*N));for(let x of [-.5,.5,1.5]){let L=Math.floor((Math.log(1/eps)+x)/eps),[z]=count(c,N,L),limit=Math.exp(-c*Math.exp(-x));rows.push({c,N,x,L,CDF:rat(z,tot),limit});}
let x=c,M=Math.floor(x/eps)-(c-1),[v]=gap(c,N,M);rows.push({c,N,gap:x,cut:M,CDF:rat(v,tot),limit:gamma(c,x)})}
console.log(rows)
```

## Three fresh archive routes and peer bridge

- [Tagged carry extreme-address all-spacing record processes](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/research/tagged-carry-extreme-address-all-spacing-record-processes.md): taking the entire marked extremal cloud rather than a scalar maximum preserves spacing records and their independence from a Gaussian address bridge. Here that separation is proved under the stricter fixed-mass/equal-length lattice constraint.
- [Erdős #50 Poisson extreme cloud across half-jump seam](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/05-knowledge/results/heraclitus_erdos50_poisson_extremes_across_half_jump_seam_20261210.md): insertion changes the conditioned mass below the local-limit scale, and density-ratio control handles rare extremes. Our tail deletion argument is a discrete independent-coordinate counterpart; no prime law is inferred.
- [Rule30 quantitative Poisson edge-lifetime extremes](https://github.com/eliottcassidy2000/math/blob/d2b1770a459270cfd078e8b7d319cff03e8cf935/05-knowledge/results/hardy_rule30_poisson_extremes_quantitative_strip_20261211.md): a named survival window and disjoint fresh inputs separate the cluster count from the maximum. Our direct Bernoulli tail split avoids overlap dependence, but the marked clock versus unmarked count distinction is the same.
- Hardy's actual joint colored-mass Gaussian is the bulk peer structure; this adds the independent extreme-point cloud and a physical Gamma spacing law. Neményi's near-packed Gumbel edge uses fixed length and residual mass; our central physical largest-block length is a sum of Gumbels, not that residual cutoff.

Not unmarked A000568, not a Rule30 impulse-center or prime-distribution proof.
