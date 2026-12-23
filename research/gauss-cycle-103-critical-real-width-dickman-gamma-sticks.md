# Critical real-width window: Dickman to gamma to uniform size-biased sticks

Cycle 118/223, 000103 (manifest title only; independent analytic probability). We interpolate the exact square Smith determinant law using real width. Nonintegral width is a tilt of the law, not a matrix with a noninteger number of columns.

For cutoff Y, L=log Y and β∈R fixed, reweight the width-zero determinant law by D_Y^(−β/L), normalized. Equivalently, replace the local geometric parameters p^(−j) by p^(−j−β/L) for j=1..n, once L>max(0,−β). Write T_Y=log D_Y/L. As Y→∞, uniformly over n≥1, T_Y converges to T_β, whose Laplace transform is
 E exp(−sT_β) = exp∫_0^1 e^(−βu)(e^(−su)−1)du/u.
For β,s on compact sets the transform error is O(1/L). T_β is the exponential tilt of T_0 by exp(−βT_0). The named prime logs converge jointly to a Poisson process with intensity e^(−βu)du/u on (0,1]. If M is its maximum,
 P(M≤m)=exp(−∫_m^1 e^(−βu)du/u),
 (T_β | M=m) =_d m(1+T_(βm)), with the latter process independent conditional on m. This makes the scale parameter itself a recursive mark, rather than keeping the wrong β at each stage.

Proof: the log transform follows by the same geometric expansion and elementary log-prime sum estimate as 102. For bounded β and s, the terms j=k=1 give the displayed integral; all other terms O(1/L) by geometric summation (for large L, j+β/L≥j−1/4 so the j≥2 or k≥2 sums are uniformly convergent with the necessary log p). The same argument for compactly supported tests proves Poisson convergence; the total's small-jump expectation is O(ε+1/L). Maximum and conditional recursion follow by restricting the Poisson process at m and rescaling. Tilt follows also by taking the ratio of Laplace transforms at β+s and β for the untilted law.

## Positive-width escape: an exact uniform stick register
As β→+∞, β T_β converges to Exp(1). Indeed the scaled point intensity is e^(−v)dv/v on (0,β], increasing to all of (0,∞); missing expected mass e^(−β) bounds the L1 coupling error. The limiting total G has Laplace exp∫_0^∞ e^(−v)(e^(−sv)−1)dv/v=1/(1+s), by differentiating the integral in s. The entire named sequence of size-biased fractions of jumps, relative to the mass remaining at each removal, is iid Uniform(0,1), independent of G. The ranked normalized masses therefore have the Poisson–Dirichlet PD(0,1) law (here given by its explicit stick construction). This is not the same as ordering by largest prime.

Here is a direct proof of the size-biased claim. For r sequential removals at distinct Poisson points x_1,...,x_r, with unselected mass t, the factorial Palm formula and the size-biased selection probabilities give joint density
 exp(−t−Σx_i) / ∏_{i=1}^r(t+Σ_{j=i}^r x_j)
 on positive x_1,...,x_r,t. Each factor x_i in the selection probability cancels the 1/x_i in intensity; the residual mass has density e^(−t). The factorial Palm formula itself follows from the elementary Poisson count identity nP(N=n)=λP(N=n−1), first for disjoint small intervals then by approximation. Transform to total G and fractions v_i=x_i/(G−Σ_{j<i}x_j). The Jacobian is G^r∏_{j=1}^{r−1}(1−v_j)^(r−j), exactly the denominator. Thus the density becomes e^(−G) times 1 on (0,1)^r. This holds for every r; the leftover normalized mass tends to zero as product iid Uniform remainders. 

## Negative-width escape: normal mass rather than a giant
For β=−b→−∞, cumulants κ_k=∫_0^1 e^(bu)u^(k−1)du∼e^b/b for fixed k≥1 by the endpoint substitution w=b(1−u), dominated convergence. After centering and dividing by exact standard deviation, T_(-b) tends N(0,1). Characteristic exponent remainder is bounded by |s|³ κ_3/(6κ_2^(3/2))→0 using the uniform cubic Taylor bound. Maximum tends 1 since expected number of marks above any fixed m<1 diverges. Nonetheless maximum/total tends zero in probability, by mean and variance: huge mass is spread over a growing population at the endpoint. There is no giant in this regime.

Three historical roots: [golden storage moving critical windows](https://github.com/eliottcassidy2000/math/commit/1cb8bae19a21dca296ae2a6f582ee437d294b48b), [critical Pollock gcd tilt](https://github.com/eliottcassidy2000/math/commit/23a53df98ea337058b67e7082db8a16884303f66), [size-biased prime insertion in Erdos 25](https://github.com/eliottcassidy2000/math/commit/9c7aed80a73c457fbef0bc6f0fd8b91aaa17e707). Peer PD(1/2,1/2) spine shows why changing the intensity, not merely using the same stick metaphor, yields a different mass law. The interpolation is a genuine tilted probability model but not an integral global bundle.
