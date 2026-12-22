# Fixed-mass certificate-length fluctuations and exact variance loss

Extend [the exact fixed-mass coefficient asymptotic](https://github.com/eliottcassidy2000/math/blob/48cba85bc63cf8d90fcced54af1c94e92d76e809/research/hadamard-jordan-robust-bank-fixed-mass-coefficient-asymptotic.md) and [Euler's Boltzmann law](https://github.com/eliottcassidy2000/math/blob/3f9fbb1d2628628b3222dc8221bd9719ab70e590/research/euler-jordan-robust-bank-equal-length-boltzmann-law.md). Fix c=b+1>=4, and sample uniformly among all marked optimal bank/partition pairs at mass n. Let d be the certificate size and B the optional size-one flag. Put A=c*pi^2/12, epsilon=sqrt(A/n).

**Theorem.** With

    V_c=(1-12(log 2)^2/pi^2)/(2c),

the random variables (sqrt(epsilon)*(d-log(2)/epsilon), B) converge jointly to independent N(0,V_c) and Bernoulli(1/3). More precisely, uniformly for bounded z=sqrt(epsilon)*(d-log(2)/epsilon),

    Pr(d=k, B=0) ~ (2/3) sqrt(epsilon)/(sqrt(2*pi*V_c)) exp(-z^2/(2V_c)),
    Pr(d=k, B=1) ~ (1/3) sqrt(epsilon)/(sqrt(2*pi*V_c)) exp(-z^2/(2V_c)),

where z is evaluated at k. The fixed-mass conditioning reduces the Boltzmann synchronization variance by the factor 1-12(log 2)^2/pi^2, approximately 0.41584; the two statistical ensembles agree in first-order length but not in fluctuations. This factor is independent of c. The actual length scale is n^(1/4).

## Joint local limit with EACH length retained

In the strict-partition ensemble of the coefficient proof, keep all c length coordinates L_j rather than just c-1 differences D_j=L_j-L_c. Both marked and unmarked cases are represented using the same physical variables, with the shifted last color for B=1. The Fourier phases are now theta_j+k phi for all colors (k+1 in the shifted color). The geometric-sum bound proving a unique major arc applies to any theta_j. The same uniform logarithmic major-box expansion therefore gives a joint lattice limit of dimension c+1, not c. Centered covariance after scaling mass by epsilon^(3/2) and lengths by epsilon^(1/2) is exactly

    M = [[2A, log(2) * 1^T],
         [log(2) * 1, (1/2) I_c]].

The new cross covariance uses int_0^infty x e^x/(1+e^x)^2 dx=log 2 by integration by parts, and E L_j=log(2)/epsilon+O(1) by a Riemann sum. Shifting the last color by one unit changes means by O(1) and does not affect this scaled limit. The matrix is positive definite since 12(log 2)^2/pi^2<1; equivalently strict Cauchy–Schwarz of the nonconstant coordinates x and 1 with weight p(1-p).

At fixed mass the Schur complement for the length vector is

    C=(1/2)I_c - (log(2))^2/(2A) J_c.

The difference coordinates D remain independent of their mean length in the limiting Gaussian, since C has a common eigenvector 1 and each difference is orthogonal to 1. On the D=0 plane all lengths equal d, so the conditional variance of that common length coordinate is

    (1/c)(1/2-c(log 2)^2/(2A))=V_c.

For the exact lattice conditional law, transform (S,L_1,...,L_c) to (S,D_1,...,D_(c-1),L_c): this is an integer determinant-one change of coordinates, with no index factor. Divide the joint local probability at (n,0,...,0,k) by the previous c-dimensional local probability at (n,0,...,0). The major-arc Gaussian density ratio yields precisely the factor sqrt(epsilon) times the one-dimensional conditional density in the theorem. Uniformity for bounded z follows from the uniform centered Fourier estimates (target phase has unit modulus). For B=1 use S'=n-1, whose scaled offset still tends to zero, and the tilted normalization q/(1+q)->1/2. Thus the conditional flag weights tend to 2/3 and 1/3 even at the local length scale. Summation on any bounded z interval is a Riemann sum; taking growing bounded intervals after the limit gives the full distributional convergence. No unproved uniform-integrability claim about convergence of moments is needed.

## Concrete four-color check

For c=4 the limiting coefficient V_4=0.0519798979179. Exact BigInt coefficients by length through n=4000 give the following illustrative scaled moments (numeric division only):

|n|epsilon times mean d|epsilon times variance d|optional frequency|
|---:|---:|---:|---:|
|100|0.647793|0.0530801|0.314151|
|400|0.669317|0.0505681|0.323795|
|1000|0.677955|0.0510712|0.327177|
|2000|0.682362|0.0513363|0.328936|
|4000|0.685499|0.0515242|0.330201|

Compare the Boltzmann variance coefficient 1/(2c)=0.125: fixing the physical dimension more than halves the variance. This is not a numerical coincidence between constants; it is precisely the cost of conditioning on the common weighted mass.

## Three fresh archived routes

* [Microcanonical gap transitions for saturated Hamilton repairs](https://github.com/eliottcassidy2000/math/commit/27e80a63fd1a21b83005276bbf1b5aebef9d4ddc) suggests retaining the exact total rather than averaging over the canonical ensemble.
* [Conditional Gaussian variance for fixed-count half-guard patterns](https://github.com/eliottcassidy2000/math/commit/eeadc91a89a937a84f08e461b5e7ebc10e005351) motivates the rank-one conditional covariance subtraction, with the mark retained.
* [Conditional Gaussian bridge for the rare totient tail](https://github.com/eliottcassidy2000/math/commit/57de4e932937cdbc17a7c7561e27406970b04d24) distinguishes the marginal tail from a condition on a separate arithmetic statistic. Here equal length and fixed mass are separate integer conditions.

Synthetic marked bank distribution, not an asymptotic for A000568, and not an unrestricted adaptive reconstruction bound.
