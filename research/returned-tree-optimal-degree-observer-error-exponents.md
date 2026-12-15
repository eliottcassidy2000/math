# Exact detection exponents for the two returned-tree samplers

The [leaf-bit separation](https://github.com/eliottcassidy2000/abstract-structures/blob/d412a1765c274ba6e14e1bff8773a5cc6c4f37c2/marked-matching-walk/leaf-bit-exponential-sampler-separation.md) distinguishes uniform physical histories H from uniform compatible named trees R after a fixed return cycle. Here are the optimal asymptotic errors for two marked representations: the entire degree histogram, and only the number of leaves. They concern the distinguishability of two samplers, not reconstruction of a named tree from degrees.

## Exact likelihood and one optimal bit for the histogram

On nonnegative Prüfer counts a=(a_1,…,a_r) of sum r−2, write
```
w_0(j)=1/j!,       w_1(j)=j+1,
Z_i=[z^(r−2)] (sum_j w_i(j) z^j)^r .
```
The two laws have mass proportional to prod_i w_0(a_i) and prod_i w_1(a_i), respectively. Conditioning on any fixed return cycle does not change their degree *histogram* laws, by simultaneous relabeling, as proved in the [chronology count](https://github.com/eliottcassidy2000/math/blob/a22621432f03f800611596f8169d441c52ae38ae/research/returned-tree-chronology-fuss-catalan-and-leaf-bias.md). Their likelihood ratio is constant on each histogram. Thus the one bit
```
      sum_i log((a_i+1)!) ≥ log(Z_1/Z_0)
```
has exactly the same optimal equal-prior error as the full histogram at each finite r. Compare this with the one-bit partner observable after an excursion: the bit is sufficient for *this decision*, not for recovering what produced it.

For 0≤s≤1 define
```
W_s(x)=sum_{j≥0} (j+1)^s x^j / (j!)^(1−s).
x_s W_s'(x_s)/W_s(x_s)=1.
P(s)=log(W_s(x_s)/x_s) − (1−s) − s log(27/4).
```
The equal-prior minimum error has exponent C_deg=−min_{0≤s≤1} P(s): error=exp(−r C_deg+o(r)). Numerically, s≈0.53428993, x_s≈0.56440004 and C_deg≈**0.00886599** (natural logs).

**Proof.** If A_s has law proportional to w_0(j)^(1−s) w_1(j)^s x_s^j, i.i.d. counts conditioned on sum r−2 realize the tilted law. The coefficient [z^(r−2)]W_s(z)^r is W_s(x_s)^r x_s^(−r+2) times that sum probability. The latter is Theta(r^(-1/2)) by the elementary lattice local limit estimate: the characteristic function has Gaussian expansion at zero and modulus strictly below one away from zero (all the weights are positive and have exponential tails). Here x_0=1, W_0=e^x, x_1=1/3 and W_1=(1−x)^−2. This proves the displayed limit of r^(-1) log affinity sum H^(1−s)R^s. Summing min(H,R) bounds the error above by half the affinity.

The function P has derivative E_s log((A_s+1)!) +1−log(27/4), since the x_s derivative cancels at the mean constraint. Its second derivative is the variance of log((A_s+1)!) after linear regression on A_s, strictly positive because that statistic is not affine on the support. Hence the minimizer is interior (P(0)=P(1)=0) and the tilted log likelihood has zero limiting drift there. Its centered sample average converges in probability under conditioning on the sum: unconditional Chebyshev costs O(1/r), and division by the conditioning mass costs O(sqrt r). On the set where |log(R/H)|≤εr, the pointwise minimum is at least exp(−εr) times the tilted mass before normalizing. That set has asymptotic tilted probability one, yielding the matching lower exponent as ε→0. All of this applies to the histogram because the likelihood depends only on it.

## The optimal leaf-only observer

Put t for the leaf fraction, h_0=1, h_1=log(27/4), and let y_i(t) solve
```
y W_i'(y)/(W_i(y)−1) = 1/(1−t).
```
With H_bin(t)=−t log t−(1−t)log(1−t), the exact rate functions are
```
I_i(t)= h_i−H_bin(t)−(1−t)log(W_i(y_i(t))−1)+log y_i(t).
```
For 0<t<1, this follows from the binomial choice of the zero counts and the coefficient `[z^(r−2)](W_i(z)−1)^(r−w)` for w leaves, using the same local estimate on the positive counts. For sequences w/r→t one may tilt to the exact mean (r−2)/(r−w) before taking the limit. The rate is strictly convex in the interior: it is the entropy cost of imposing both a zero fraction and a mean on a distribution supported on all nonnegative integers; the joint sufficient statistics (zero flag, count) have positive definite covariance, and after fixing the mean the remaining variance is positive. Equivalently differentiate the displayed one-dimensional saddle. The unique zeros are at t=1/e and t=4/9 respectively. The Chernoff bound for the joint zero flag and sum, divided by the polynomial sum-conditioning probability, gives the corresponding one-sided tail exponent on each side of its minimum; the single-count mass gives its matching lower bound.

There is a unique crossing t_* between those zeros, where I_0(t_*)=I_1(t_*). Thresholding the leaf count there attains exponent I_0(t_*); any decision based only on leaves has error at least half the smaller of the two masses at w≈t_*r, and hence cannot improve it. Numerically t_*≈**0.40461230**, exponent **0.00691384**. At the simple 40% threshold the limiting worst exponent is about 0.00528837. The degree-histogram bit retains more than the best leaf-only test; this compares two explicit readout restrictions, not the optimum when the entire named tree (including its edges) is available.

For numerical reproduction, find x_s or y_i by monotone bisection on the mean. In the W_s sum the term recurrence is t_j/t_(j−1)=x (j+1)^s/j; its factorial tail for s<1 makes direct summation sufficient (s=1 is the rational endpoint). Find s by bisection on P'(s), and t by bisection on I_0−I_1. Decimals here are approximations to the exact variational formulas.

Archive parallels: [the mixed-depth equal-return read](https://github.com/eliottcassidy2000/math/blob/ccf3de6fa18dfee09db55f251481472bf1631f29/research/fermat-equal-present-two-lag-sharp-antipodal-transition.md) uses a finer probe only where the coarse one ties; [the squarefree cut of a Petersen tree](https://github.com/eliottcassidy2000/math/blob/bba50001d219763be0aba5ec456f519e8781f1a6/research/duad-joint-seam-budget-and-p2qr-marked-split.md) has the same totals and different distributions; [the visible pair filtration](https://github.com/eliottcassidy2000/math/blob/b377b0306050780d1a5adc30b5c9940f33cce626/research/fus-matching-pair-filtration-exact-relaxation.md) gives an independent example of sharp relaxation depending on the selected observable.
