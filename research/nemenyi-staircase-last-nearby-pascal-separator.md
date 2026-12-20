# The last nearby staircase separator has a Pascal law

Take consecutive active sites A={0,2,…,2n}, n≥1. First take the radius limit conditioning on exactly n−1 of the n inactive cofactor sites escaping. In the resulting law, let J be the sole remaining site. Then

    Pr(J=j) = C (2^n n!)² / [binom(2n,n) ∏_(i=0)^n (2i−j)²],
    j odd, C=4/π².

In the second limit, n→∞, (J−n)/√(n/2) converges to a standard normal, with a lattice local limit in its central window. Yet the probability of missing the entire active bank is exponentially small, with sharp constant:

    Pr(J<0 or J>2n) ~ (2/√π) 4^(−n)/√n.

This is a conditional cofactor statistic, neither a prime-gap law nor a uniform-in-n statement about the first radius limit.

## The Pascal direction

By the [far-near quotient theorem](https://github.com/eliottcassidy2000/math/blob/54d672ad127b925a96ec3eb57ca564eef3cff497/research/hadamard-staircase-far-near-polynomial-quotient.md), the nearby projection deletes polynomial directions of degrees 0,…,n−1. Its one unit direction is the alternating Pascal row ((−1)^i binom(n,i)) normalized by sqrt(binom(2n,n)). In fact its inner product with any polynomial of degree below n is the vanishing nth finite difference; its squared norm is Vandermonde convolution. The rank-one projection law is the square of its Cauchy transform, and partial fractions give

    Σ_i ((−1)^i binom(n,i))/(2i−j) = 2^n n! / ∏_(i=0)^n (2i−j).

To check signs, the coefficient of 1/(2i−j) on the right is 2^n n! / ∏_(l≠i)(2l−2i) = (−1)^i binom(n,i). The row is unit length in odd-site coordinates by the [reciprocal isometry](https://github.com/eliottcassidy2000/abstract-structures/blob/3e3d59f3d04bcb5b036ac9b749227c40e714ee5e/abstract-concepts/staircase-reciprocal-cofactor-total-mass.md), so no uncomputed normalizer remains. At n=2 each internal site has probability 32C/27, agreeing with the (1,−2,1) quotient.

## Interior window

Write W_k=Pr(J=2k+1), 0≤k≤n−1. The absolute product in the denominator is (2k+1)!! (2n−2k−1)!!. Therefore

    W_(k+1)/W_k = ((2n−2k−1)/(2k+3))².

The mode is at j=n if n is odd, and the two modes are n±1 if n is even. Put x=k−(n−1)/2. The log ratio is twice log(1−t)−log(1+t) in parentheses, with t=(2x+1)/(n+1). Summing on either side of the center gives for |x|=O(√n) the log weight relative to the mode equal to −4x²/n+o(1), uniformly on each such window. For domination, on the upper half use log((1−t)/(1+t))≤−2t; reflect on the lower half. Summing yields Gaussian domination of the unnormalized relative weights, and the exterior probability below vanishes. The Riemann sum of exp(−4x²/n) is asymptotic to √(πn)/2. Thus, uniformly in the central windows,

    Pr(J=j) = (2/√(πn)) exp(−(j−n)²/n) (1+o(1)).

The exponent corresponds to variance n/2 in site coordinates, rather than in the index k.

## Exterior

By reflection it suffices to consider j=−2s−1, s≥0. Its successive probability ratio in s is ((2s+1)/(2s+2n+3))². The s=1 term is smaller than s=0 by (2n+3)^−2. The ratios after s=1 are bounded by those for n=1, whose products telescope to a summable sequence: the product of squared ratios from t=1 up to s−1 is [15/((2s+1)(2s+3))]². Thus the whole exterior mass is twice the probability at −1 times 1+O(n^−2). The endpoint value is exactly

    Pr(J=−1) = C · 16^n / [(2n+1)² binom(2n,n)^3].

Stirling gives the claimed exterior law. The same alternating Pascal row is the signed ancestor of a binary Rule 90 impulse: reducing modulo two retains its Pascal support but loses the signs that make all lower moments vanish. The localization here uses those integer signs before squaring; the XOR shadow alone does not give these probabilities.
