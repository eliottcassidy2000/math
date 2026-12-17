# The unrestricted positive Pascal bank is factorial with exponent 1+1/e

The [all-order minimum theorem](https://github.com/eliottcassidy2000/math/blob/64fea4164bc164bf4ad4871f1412cf637cd9c8f2/research/gilbreath-positive-pascal-banks-uniform-all-order-proof.md) identifies the unique shortest unrestricted bank. Let X_n be its nth coordinate (starting X_0=0, X_1=1, X_2=3). Then for an explicit constant C>0,
```
X_n = C n! n^(−1−1/e)(1+O(1/n)),
sum_(n≥0) X_n/n! = e(e+1).
```
In particular X_n/X_(n−1)=n−1−1/e+O(1/n). This is the growth law as the order itself increases with the prefix, not the fixed-cap exponential law and not a prime-occurrence estimate.

## The binomial fold becomes a solvable differential equation

Set F(t)=sum X_n t^n/n!, and Y_n=sum_(i=0)^n (−1)^(n−i) binom(n,i)X_i. The source recurrence becomes
```
X_(n+1)=(n+1)X_n−n X_(n−1)+1−Y_n  (n≥2).
```
The same formula at n=0 gives X_1, while at n=1 it misses X_2 by 1. That single small-boundary defect gives a term t in the differential equation:
```
(1−t)F'=(1−t−e^(−t))F+e^t+t,    F(0)=0.
```
The signed binomial transform has exponential generating series e^(−t)F(t). The equation, with coefficients analytic near zero and only t=1 a possible finite singular point, justifies the power-series manipulation and analytic continuation to a slit neighborhood of the closed unit disk.

## The amplitude is nonzero and has the required sign

Write α=e^−1. Choose the entire function g with g(1)=0 and
```
g'(t)=1−(e^(−t)−α)/(1−t).
```
The removable singularity is filled at 1. The homogeneous integrating factor is e^g(1−t)^α. Put J(u)=e^(−g(u))(e^u+u). Then for real 0≤t<1,
```
F(t)=e^g(t) (1−t)^α integral_0^t J(u)(1−u)^(−1−α) du.
```
Subtract J(1)=e+1 from the integrand. The constant part yields an analytic term at 1 with limit J(1)/α. The remainder has a finite integral at 1, and the missing interval from t to 1 becomes analytic after multiplication by (1−t)^α: expand J(u)−J(1) in its Taylor series. Consequently near 1, F is an analytic germ plus `D e^g(t)(1−t)^α`, where
```
D = −J(1)/α + integral_0^1 (J(u)−J(1))(1−u)^(−1−α) du.
```
Here D<0 directly: g'(u)<1 for 0≤u<1, so J'(u)=e^(−g(u))[(e^u+1)−g'(u)(e^u+u)]>0. The finite integral is nonpositive. The singular amplitude is therefore not accidentally killed by the diagonal recurrence. Since F has nonnegative coefficients, its finite limit at t↑1 also gives the asserted sum.

The [Flajolet–Odlyzko transfer theorem](https://algo.inria.fr/flajolet/Publications/FlOd90b.pdf) gives C=D/Γ(−α)>0 and a full expansion in descending powers of n by expanding e^g at 1. In particular the first two asymptotic orders justify the ratio formula. Equivalently, subtract the analytic Taylor polynomial at 1 through any fixed degree and apply transfer to the single remaining family of nonintegral powers. The reciprocal e is exactly the residue determined by the signed transform multiplier at the first singularity.

The exact source prefix begins 0,1,3,7,19,63,271,1443,9255,68967. The all-order discrete result supplies the minimizer, while the analytic calculation supplies its scale and an explicit amplitude. The [binary fold bookkeeping](https://github.com/eliottcassidy2000/math/blob/a861ee8ff1229025b9b3b0974c8d0acf3f969051/research/gilbreath-arbitrary-depth-compact-repair-plotkin-law.md), [first-exit carry distinction](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md), and [marked transfer atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) motivate keeping the exceptional first coefficient until after the transform. It changes the amplitude and the exact sum, not the indicial exponent. This stays strictly before selection of primes.
