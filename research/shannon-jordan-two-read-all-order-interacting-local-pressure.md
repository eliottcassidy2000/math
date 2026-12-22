# Entire sparse two-read hard-core pressure: explicit all-order interacting crossover coefficients

Dec 22. Follow-up to [Cauchy's now-complete exact sparse saddle](https://github.com/eliottcassidy2000/math/blob/bbe8c87ee2966c76bacbc2eb7d07163642b0be0b/research/cauchy-jordan-two-read-full-sparse-saddle-largest-block-law.md), [Riemann's critical TV cliff](https://github.com/eliottcassidy2000/math/blob/20cf725c0c9e56ed275d00f411e1d77e774aa111/research/riemann-jordan-two-read-critical-hard-core-poisson-tv-cliff.md), Gauss's mass correction and [our all-order independent-bank inversion](https://github.com/eliottcassidy2000/math/blob/a0c7eff3b48e808ce3dcf876f3ea9fe8808e3fa3/research/shannon-jordan-sparse-all-order-closed-lagrange-crossovers.md). The new ingredient is a uniformly accurate LOCAL pressure replacement in the entire sparse regime, and EXPLICIT rational coefficient extraction for the coupled saddle, with all hard-core interactions already included.

For the interacting two-read rung, the exact series at length d is
    F_d(q)=(1+q^(d+1)) q^(3T_d) (q;q)_d^(-3) P_(d-1),
where a_j=e^(2tau j)(1-e^(-tau j))^3, q=e^-tau, P_-1=P_0=1, P_j=P_(j-1)+a_j P_(j-2).

## 1. Local pressure replacement including the physical boundary

Let lambda(a)=(1+sqrt(1+4a))/2 with analytic branch near zero, a(x)=e^(2x)-3e^x+3-e^(-x), and psi(x)=log lambda(a(x)). Uniformly when tau*d→0 real and even in a fixed-relative-radius complex disk around a positive tau,
    log P_(d-1)=sum_(j<d) psi(tau j)+O((tau d)^6).
In particular the error is o(1) throughout the sparse regime, regardless of the number of interacting pairs.

Proof: the actual ratio r_j=P_j/P_(j-1) obeys r_j=1+a_j/r_(j-1). Both r_j and lambda_j=lambda(a_j) stay within O(a_max) of 1 on this disk, where a_max=O((tau d)^3). Subtract their recurrence to get
    r_j-lambda_j = a_j[(lambda_j-lambda_(j-1))-(r_(j-1)-lambda_(j-1))]/(r_(j-1)lambda_j).
The Lipschitz contraction is O(a_max), while the total variation of a_j on the slowly varying path is O(a_max) by the derivative bound |a'(x)|=O(|x|²). Summing absolute errors gives O(a_max²); logarithms preserve the estimate. The same uniform complex bound gives first and second derivative errors O(a_max²/tau) and O(a_max²/tau²).

More precisely for real tau*d→0,
    log P_(d-1)-sum psi(tau j)
       = a_(d-1)^2/2 + O(a_max³+a_max²/d).
Indeed the above difference recurrence gives r_j-lambda_j=a_j(a_j-a_(j-1)) with total error O(a_max³), using a_0=0. Summing a_j delta a_j gives a_end²/2 plus half sum(delta a_j)^2; the latter is O(a_max²/d). This is an actual boundary price, not a large-order cluster fit.

## 2. Explicit coefficient hierarchy with all interactions retained

Put m=3d, W=3 T_d, M=n-W/2, tau0=m/M, z=d*tau0. Let
    L(x)=log[(x/2)/sinh(x/2)] = sum ell_k x^k,
    ell_(2k)=-B_(2k)/[(2k)(2k)!], ell_(odd)=0.
Define for k>=1
    b_k(d)=ell_k (sum_(j<=d)(j/d)^k)/d
           + [x^k]psi(x) (sum_(j<d)(j/d)^k)/(3d),
    f_d(u)=-sum_(k>=1) k b_k(d) u^k,
    gamma_(d,k) = -[u^k](1+f_d(u))^(k+1) / [k(k+1)].

Then for fixed J>=0, d→infinity and d=o(n^((J+1)/(2J+3))),
    a_2(n,d) ~ 2 M^(m-1)/[(m-1)!(d!)³] * exp(m sum_(k=1)^J gamma_(d,k) z^k).

Proof. By Cauchy's established true hard-core exact-saddle local limit, the prefactor is (1+o(1)) tau0/sqrt(6pi d) times the exact integrand. In the sparse regime the optional mark tends to 1/2. Replacing log P by the local pressure above changes the total exponent by o(1) and its derivatives by negligible amounts relative to mass variance m/tau², so replace the exact saddle by the stationary point of the analytic local pressure. (Equivalently use the local limit at this point: its mean differs from the true target by O(a_max²/tau+d)=o(sqrt(d)/tau).)

Write tau=tau0*y. The corrected phase after the recentered volume is m Phi(z), where
    Phi=y-1-log y + sum b_k z^k y^k,
    y=1+f_d(z y)
by stationarity. With U=z y, the envelope derivative gives z Phi'(z)=-f_d(U), U=z(1+f_d(U)). Lagrange inversion and differentiation of (1+f_d)^(k+1) give exactly the displayed gamma coefficient. The analytic functions a,lambda,L are uniformly bounded on a sufficiently small fixed disk and the normalized moment averages are <=1. Implicit contraction therefore bounds the Taylor remainder uniformly by O_J(z^(J+1)). Multiplied by m this is O(d^(2J+3)/n^(J+1)), giving the claimed validity range. This is an explicit finite-d formula: no raw activity truncation or independent Poisson replacement after its breakdown.

For the continuum limit b_k^infty=(ell_k+[x^k]psi/3)/(k+1). If d~u n^(k/(2k+1)), the ratio to the (k-1)-term interacting expansion tends to exp(3^(k+1) gamma_k^infty u^(2k+1)). Hence the whole coupled crossover hierarchy, including the next 9/19 crossover after the third cluster order, is explicitly computable.

## 3. First rational coefficients and the 9/19 term

The local pressure coefficients themselves are rational:
    log lambda(a) = sum_(j>=1) (-1)^(j-1) binom(2j,j) a^j/(2j)
and a(x)=sum_(k>=3)(2^k-3-(-1)^k)x^k/k!.
The table lists (order k, independent all-long gamma_k, interacting gamma_k, difference multiplied by 3^(k+1)), exact rational pairs:
[[1,["0","1"],["0","1"],["0","1"]],[2,["-1","72"],["-1","72"],["0","1"]],[3,["0","1"],["1","12"],["27","4"]],[4,["-41","129600"],["4279","129600"],["81","10"]],[5,["0","1"],["1","48"],["243","16"]],[6,["-3749","342921600"],["-32583569","342921600"],["-232713","1120"]],[7,["0","1"],["-11969","129600"],["-969489","1600"]],[8,["-185201","411505920000"],["-34847294561","411505920000"],["-186680943","112000"]],[9,["0","1"],["126169321","685843200"],["3406571667","313600"]],[10,["-3045727","149376648960000"],["48010197337253","149376648960000"],["1964053652031","34496000"]]]
Thus the new order 7, 8 and 9 corrections to the all-long count have constants respectively -969489/1600, -186680943/112000, +3406571667/313600 in the recentered scaling d^(2k+1)/n^k. The ninth order is genuinely positive, unlike the previous collision penalty. These coefficients use exact recentering M and finite-d moment sums at lower orders; substituting limiting moments prematurely can lose subleading terms. In particular at d~u n^(9/19), ratio to the EIGHT-term interacting formula tends to exp((3406571667/313600) u^19). Retaining all nine terms is valid through d=o(n^(10/21)).

Consistency with Gauss's 6/13 result: use the exact all-long saddle tau_L rather than the recentered tau0 and write mu=sum a_j(tau_L). The quadratic term of log lambda gives -(3/2)sum a_j², while reoptimizing the saddle shifts the exponent by -mu'(tau_L)^2/(2 V_L)~ -3 mu²/(2d). At d~u n^(6/13) these reproduce exactly -50301 u^13/224 after subtracting mu. Our displayed rational constants use a different (explicitly stated) base M and Lagrange-normalized expansion.

## 4. Replay and fresh archive transfers

Numerical path-ratio comparisons against the local pressure for d=20,100,1000,10000 and tau*d=.1,.03,.01 show the normalized boundary correction (log P-sum psi)/a_end² approaching 1/2, consistent with the proved error term:
[[20,0.1,4.422737412803149e-7,0.54589830320423],[20,0.03,3.0188185301148127e-10,0.5473968147998632],[20,0.01,4.070075084117641e-13,0.5484350381828774],[100,0.1,5.284366554614284e-7,0.507133816241117],[100,0.03,3.600048702071326e-10,0.5090674899217179],[100,0.01,4.838348756472551e-13,0.5088336750773101],[1000,0.1,5.492933731199301e-7,0.49881779212049876],[1000,0.03,3.740590597683946e-10,0.5008485195595257],[1000,0.01,5.113683456715867e-13,0.5093208723829828],[10000,0.1,5.514095171577083e-7,0.49799423299352],[10000,0.03,3.754927618837556e-10,0.5000453622146974],[10000,0.01,5.573315246809596e-13,0.5521039229683172]]
All rational coefficients through order 15 were computed via formal polynomial products; the proof, rather than numerical signs, establishes their role.

* [October linear-forest loop engine/cluster expansion](https://github.com/eliottcassidy2000/math/commit/2bf99b9fff7dd37bbafd6dcef24c517392eee091) motivates resumming all path interactions with a transfer eigenvalue rather than stopping at birthday collisions.
* [June S3b THM-340..342 bivariate GF and cluster expansion](https://github.com/eliottcassidy2000/math/commit/9a466a97adc25921881be1092f27743240cb0a37) suggests the exact algebraic activity before imposing the saddle.
* [S599t tournament partition-function/free-energy cluster expansion](https://github.com/eliottcassidy2000/math/commit/139f000a9ca2b3842b3b1e64db931619ed182896) separates the free-energy function from the microscopic marks. The present local pressure replacement has an explicit small boundary error; it is not a theorem about tournament isomorphism counts.

This completes explicit all-order sparse interacting coefficient asymptotics, conditional on the already-proved full sparse saddle LLT. The interacting packed edge and unmarked A000568 are separate targets.
