# The weight law recovers the whole empirical law of dual torsion marks

The [full unit-bank distance law](./cubic-three-torsion-full-unit-bank-one-third-distance.md) and [Euler's local norm calculation](https://github.com/eliottcassidy2000/math/blob/5406ec76381e7d3a97f14345e12c88f48b029ab0/research/cubic-three-torsion-full-bank-one-third-distance.md) give a marked word weight for each global class. These individual weights determine much more: all projective frequencies of the local linear functionals acting on the global group, with an averaged total-variation error of order K^-1/2 and no separate rank cutoff.

For a fixed family and bank of K auxiliary primes as in the cited notes, let B=B(C), and write each local coordinate as a functional l_i in the F_3-dual B*. Put l_i=0 if the unit quotient is inactive, and take the symmetric empirical measure
```
mu_C = (1/(2K)) sum_i (delta_(l_i)+delta_(-l_i)).
```
This measure lives on B* for the same field C, and does not depend on the arbitrary sign of any chosen local generator. Let rho_i=p_i/[2(p_i+1)], theta_i=2rho_i/3, and rho_bar=avg_i rho_i. The comparison measure on that *same* B* is
```
nu_C = (1-rho_bar) delta_0 + rho_bar Uniform(B*).
```
With the discriminant limit first for each fixed bank, and c0=Avg(|B|−1), we have
```
limsup Avg ||mu_C-nu_C||_TV <= (3/(4K)) sqrt(c0 sum_i theta_i(1-theta_i)).
```
The right side is at most 3 sqrt(c0)/(8 sqrt K). This compares the entire projective register, not just the nonzero fraction of one class. It neither reconstructs the signs of individual coordinates nor gives a uniform growing-modulus estimate.

## Fourier proof and exact reconstruction

Fix an additive cube root of unity. At x in B, the i-th Fourier contribution is 1 when l_i(x)=0 and -1/2 otherwise. Consequently
```
hat_mu_C(x)=1-(3/2) w(x)/K.
```
This shows that the exact weight table for the **named** classes determines mu_C by Fourier inversion. A list of weights with the class names removed does not suffice for that inversion. For x≠0 the target Fourier coefficient is 1−rho_bar, so the error is −(3/2)(w(x)/K−theta_bar). At x=0 the error is zero.

Parseval and Cauchy–Schwarz on the dual give the pointwise bound
```
||mu_C-nu_C||_TV <= (3/4) sqrt(sum_(x≠0) (w(x)/K−theta_bar)^2).
```
The factor from the size of the dual cancels between those inequalities; the sum is not artificially multiplied by the dimension or cardinality of B*. The weight generating function says that the limiting mean of the sum inside the square root equals c0 times the variance of K^-1 times the Poisson-binomial random variable of parameters theta_i. Jensen gives the claimed bound. This argument uses only the zero/nonzero weight distribution and not oriented cylinder counts.

One can instead condition on a prescribed local activity mask with m>0 live places and restrict the register to those places. The comparison is then Uniform(B*) and the corresponding bound is sqrt(2c0)/(4 sqrt m), since the weight law on that mask is Binomial(m,2/3). In both versions total variation bounds the simultaneous error for **any** subset of projective directions, including subsets defined using a fixed collection of classes.

## Application to whole linear subspaces

For a subspace S of B of rank d, a place tests some member of S nontrivially exactly when its functional is outside S^perp. Total variation therefore controls, for all S at once, the discrepancy between its observed support fraction and rho_bar(1−3^-d). Equivalently the exact support count is the sum of the weights of nonzero x in S divided by 2·3^(d−1). The target is a statement about first moments of local marks evaluated on a varying global group, not a law for the distribution of that group itself.
