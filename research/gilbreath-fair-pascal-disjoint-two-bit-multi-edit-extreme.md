# The sharp fair-Pascal extreme for m disjoint two-bit edits

The [independent one-edit proof](https://github.com/eliottcassidy2000/math/blob/fa99cfa20adb048848847117fddccfbe1d433bb4/research/gilbreath-fair-pascal-one-edit-sharp-endpoint-discrepancy.md) and [count-normalized proof](https://github.com/eliottcassidy2000/math/blob/fe65ab398eca21ca1e53ebb9f5e71c352879e343/research/gilbreath-dyadic-fair-parity-sharp-single-adaptive-edit.md) single out two-set-bit addresses. They do not say how the extremes combine: two edits on the same output cancel. The half-gap audit's [shared-fault interpretation](https://github.com/eliottcassidy2000/math/blob/494e4a7fcb7960f44d441b9934ac5e9381ea1387/research/gilbreath-million-append-one-raw-parity-fault-sharp-bank.md) suggests tracking the XOR of the physical supports, not adding individual edit scores.

**Theorem.** Let N=2^d and take iid fair raw parities. Fix m≥1. Among all banks of m adaptively chosen two-bit raw addresses that use **2m distinct digits**, the largest absolute change in the full output one-count, divided by sqrt(N log d), converges in probability to
```
sqrt(m(1−4^(−m))).
```
In particular two disjoint two-bit edits give the exact restricted constant sqrt(15/8), not twice the one-edit constant. This is also a lower bound for the unrestricted two-edit model. Optimality for arbitrary address types and overlaps is not claimed.

## Centered support and the exact overlap inequality

The invertible subset Pascal transform makes the output signs independent Rademachers. A bank is a matching A of m disjoint digit pairs. Its toggled support is the indicator f_A(x) that an odd number of pairs of A are contained in x. Write the count change as the signed sum on that set (up to sign), and center it by subtracting p times the total signed sum, where p=(1−2^(−m))/2. The common subtracted term is O_P(sqrt(N)). The centered variance is Nv with v=p(1−p)=(1−4^(−m))/4. There are Θ_m(d^(2m)) banks, so subGaussian tails give the upper bound with constant sqrt(4mv).

For the lower bound, compare A and B sharing l digits, regardless of how those digits are paired. The sign 1−2 f_A is a product over the m pairs of the factor 1−2xy. Conditional on the shared digits, a pair with zero, one, or two named coordinates has conditional squared mean averaged over those named bits equal to 1/4, 1/2, or 1. Thus the conditional squared mean for the whole product has average 4^(−m)·2^l, **independent of the arrangement of the shared digits**. The mean squared is 4^(−m). Conditional on the shared digits the two remaining cube functions are independent; Cauchy–Schwarz now bounds the correlation of their centered sums by
```
rho_l <= (2^l−1)/(2^(2m)−1) <= l/(4m−l),     0 <= l <= 2m.
```
For the last inequality put r=2m. The endpoints are immediate; l=1 follows from 2^r≥2r. For 2≤l<r, increasing (2^l−1)/l shows that the first ratio divided by l is less than 1/[2(r−1)], which is at most 1/(2r−l).

## Rare-event witnesses across the matching bank

Normalize each centered sum to variance one and take threshold t=2 sqrt(m a log d) for fixed a<1. Its Gaussian upper tail is of order d^(−2ma)/sqrt(log d), so the mean count of exceedances diverges. For each pair of banks divide the cube by all their named coordinates (at most 4m); compare the independent sums on those groups to equal-variance Gaussian sums using the univariate [Berry–Esseen inequality](https://doi.org/10.1090/S0002-9947-1941-0003498-3). Conditioning on other groups leaves an interval for the current group. Multiplying the fixed group count by the interval approximation error gives O_m(N^(−1/2)) per joint comparison, negligible even after summing all polynomially many pairs.

Banks with no common digit have zero covariance and Gaussian independence. Banks with l≥1 common digits number O_m(d^(4m−l)); their Gaussian joint exceedance is at most exp(−t²/(1+rho_l)) by the tail of their sum. Dividing their total by the square of the mean gives a factor at most O_m(log d · d^(−l(1−a))). It vanishes for each l. The second moment proves an exceedance with probability tending to one, and taking a arbitrarily close to one proves the lower bound. Thus the geometry of the overlap, rather than an assumption of independent edited outputs, justifies the exact constant.
