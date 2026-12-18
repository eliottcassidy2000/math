# The one-clock Artin comparison for every odd moment

This extends the [cubic one-clock split](https://github.com/eliottcassidy2000/math/blob/c6ea55d0ac726c8160347e76dacf74f417115bf5/research/integer-valued-triangle-artin-cubic-one-clock-split-window.md), itself following [Euler's linear slope average](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5d3f73b55d8c6f02e75d6d621de63c9808d8107a/sources/split-witt-artin-cubic-linear-irrational-clock.md). The divisor-location and filter inputs are unchanged.

## Two partitions of the same clock

Let G(t)=sum_gamma a_gamma exp(i gamma t)+o(1), with distinct real frequencies, real coefficients, and A=sum|a_gamma|<infinity. Fix r>=1 and use r positive ports (the first marked) and r+1 conjugated ports. Both port lists partition t. Write

    x_i = t/r + d_i(t),           1 <= i < r;
    x_r = t/r − sum_(i<r) d_i(t);
    y_j = t/(r+1) + e_j(t),       1 <= j <= r;
    y_(r+1) = t/(r+1) − sum_(j<=r) e_j(t).

Choose all 2r−1 perturbations to be distinct powers t^alpha, with 0<alpha<1. For sufficiently large t every port is nonnegative and at most t. The first marked positive port is x_1 (when r=1 this is x_r=t). Then

    lim_(T→infty) (1/T) integral^T G(x_1+s) product_(2<=i<=r) G(x_i)
                    product_(j<=r+1) conjugate(G(y_j)) dt
       = sum_gamma a_gamma^(2r+1) exp(i gamma s).

The fixed initial interval can be discarded; the latest sample is T+|s|, and there is just one averaging variable. At r=1 the signs of the square-root perturbation can be exchanged to give the cubic split with a square-root port; the displayed generic formula instead has both negative ports asymptotic to t/2.

Indeed the perturbation at a positive port compares its frequency with the last positive port; the negative perturbations compare each negative frequency with the last negative port. When those comparisons all vanish, the leading coefficient of t is the difference of the two common frequencies. Nonmatching tuples therefore have a nonzero coefficient at some scale. On [epsilon T,T] the derivative of the dominating nonzero term c t^beta is uniformly asymptotic to c beta t^(beta−1) and is eventually monotone (or constant for a linear-only phase). First-derivative integration gives a normalized O_(epsilon,tuple)(T^(−beta)) bound; then let epsilon decrease to zero. Absolutely summable coefficients license dominated convergence; all ports go to infinity, so replacing G by its limiting series has Cesàro error o(1). No frequency separation is asserted globally.

## Exact rank cutoff for this type of clock

Consider any additive split in which the port times are finite linear combinations of k distinct powers t^alpha, using exponents in (0,1], and the signed port sums agree exactly. The matching conditions are linear on the 2r+1 frequencies. Their rank must reach 2r if this architecture is to work for **every** real frequency set. In fact if the rank is lower, the kernel includes a nonconstant vector. Put coefficient +1 at each distinct coordinate of that vector and zero elsewhere. At lag zero the unmatched resonant tuple adds a positive extra term; each matched or extra resonant tuple contributes +1, so cancellation is impossible. This is a finite positive-spectrum obstruction. Our construction reaches rank 2r, exactly the dimension of the quotient by the diagonal, so the number of scales is sharp in this architecture. This does not rule out other nonlinear or multivariable readouts.

For example with two positive and three negative ports one may use the exponents (1,3/4,1/2,1/4); the coefficient matrix has rank four. A finite replay uses frequencies {−1,0,1} with coefficients {1,−2,3}: all 240 nonconstant five-tuples have some nonzero coefficient, and the surviving signed sum at lag zero is 1−32+243=212.

The resulting Toeplitz family has positive semidefiniteness exactly when every signed coefficient a_gamma is nonnegative (finite-scale isolation follows the same argument as in the cubic result). Odd powers preserve the sign; even powers erase it. Higher powers do not automatically improve robustness: with amplitude normalized to max|a_gamma|=1, a small negative atom has magnitude |a_gamma|^(2r+1). This is an exact comparison-side readout and a rank obstruction, not Artin holomorphy or cross-prime gluing.
