# An exact height–entropy identity for a stationary projective strip

In the [centered saturated strip model](https://github.com/eliottcassidy2000/math/blob/ab25d298/research/absolute-shtuka-projective-strip-infimum-attained-finite-rows.md), let a minimizing profile have height H and positive masses a_j for j=1,...,H. Put r_j=a_j/(2 phi(j)), let U be the log-distance potential of its slope marginal, and write E for the determinant energy, including the row labels. Set
`L=exp(lambda-U(0))`, where lambda is half the common active mass derivative. Then
```
H < L <= H+1,
E + 3/2 + log 2
  = KL(a || uniform[1,H]) + sum_j a_j log(j/phi(j)) + log(L/H).
```
In particular H is the largest integer strictly less than
`2 exp(E+3/2+entropy(a)+sum_j a_j log(phi(j)/j))`.
The two independent penalties (uneven mass and arithmetic row cost) and the nonnegative rounding term spend one exact budget. This is a stationary-profile test, not a numerical value or an upper bound on the best height across all profiles.

## Proof

Extend the energy to unnormalized masses in these same saturated intervals, and scale all masses by t near one. This scales the lengths by t and the slopes by t; determinant logs increase by log t. The raw quadratic energy is therefore t²(E+log t). Its derivative at one is 2E+1.

The derivative from a single row is 2[log j+U(r_j)+S], where S=sum a_i log i. The extra S is common to all rows; dropping it for a fixed-mass transfer gives the usual lambda rule. Since the a_j sum to one, differentiation along simultaneous scaling gives 2(lambda+S)=2E+1. Thus lambda=E+1/2-S. The same variation could be stated as a virial identity for the pair log kernel and does not depend on the discrete finite-size logarithmic cancellation.

For every active row j, lambda=log j+U(r_j)>log j+U(0) by strict radial increase. An inactive row has one-sided derivative at slope 0; comparing against any active row gives lambda<=log j+U(0). Consequently H<L<=H+1, including the possibility of a tie at the next inactive row.

The potential at the center is U(0)=sum a_j(log(a_j/(2 phi(j)))-1). Substituting it and using KL(a || uniform)=log H-entropy(a) gives the identity. It applies to stationary strictly centered interval profiles satisfying the inactive inequalities, not only to the global minimum.

For instance, the [certified below-disk trial](./absolute-shtuka-projective-215-row-half-disk-witness.md) makes the total budget for any global minimizer strictly less than log(pi/3)+1/2. Thus checking only stationarity at positive rows is insufficient: the inferred L must also lie in the unit interval immediately above the row height. Conversely this check covers every omitted row at once.
