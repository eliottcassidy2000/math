# Signed second-order law for the after-span adjacency wheel

[Hadamard's uniform Gumbel window](https://github.com/eliottcassidy2000/math/blob/04bbde21c37d6e10c38125c4feef5eeee085b0c5/research/hadamard-gilbreath-adjacency-wheel-poisson-gumbel-window.md) describes random marked-safe CRT phases after the tape span. Here the first correction is explicit, has a sign, and determines the whole missing-hole law up to order j^−2. This is conditional on the initial phase (or its remaining hole count); it does not predict occurrence of a consecutive-prime run.

## Exact inputs and expansion

Let j named holes remain. For p above the span the probability the p-residue hits any specified hole is b_p=1/(p−k), where k protected marks are excluded; a draw can hit at most one hole. These are independent draws. Write

    s = product_p (1−b_p), lambda = js, A = sum_p b_p²,
    K = 1/j + A, pi(n) = exp(−lambda) lambda^n/n!.

Extend pi by zero at negative n. For bounded lambda, the remaining-hole count U has the signed approximation

    P(U=n) = pi(n) − (lambda² K / 2)
                  [pi(n) − 2pi(n−1) + pi(n−2)] + e(n),
    sum_n |e(n)| = O(j^−2),

uniformly over tapes, initial phases and cutoffs. In particular,

    P(U=0) = exp(−lambda) [1 − (lambda²/2)(1/j+A)] + O(j^−2).

The two deficits have separate origins: sampling distinct initial hole names (1/j), and competition for a single phase at each later prime (A). At the Gumbel clock −log s=log j+c, with bounded c, the error in the plain Poisson answer is strictly negative and of order j^−1. For the corrected smooth clock, add e^(−c)K/2 to c to cancel the leading deficit. A deterministic whole-prime step can overshoot by O(1/j); random activation of the last draw interpolates the clock without affecting the proof, by replacing its b_p with a fraction of b_p.

The coefficient can equally be computed from the exact two-hole deficit: replacing K by 1−(1−1/j) product_p[1−1/(p−k−1)²] changes the signed approximation only at order j^−2. The law therefore has a second-order description from the mean and variance alone in this window, not an exact description at arbitrary orders. The leading TV distance is (lambda² K/4) times the l¹ norm of the displayed second difference of pi, up to O(j^−2).

## Proof

The r-th factorial moment is (j)_r product_p(1−r b_p). Divide by lambda^r and call the result H_r (zero for r>j). We have 0≤H_r≤1 by Bernoulli's inequality. Distinct offsets after the span imply p−k≥j, and the denominators are distinct integers. Hence max b_p≤1/j, sum b_p²=O(1/j) and sum b_p³=O(1/j²). The same bounds hold with one fractionally activated draw.

For r≤j^(1/4), logarithm expansion gives

    log H_r = −r(r−1)K/2 + O((r³+r)/j²).

The falling factorial contributes sum_{i<r} log(1−i/j); the draws contribute sum_p [log(1−r b_p)−r log(1−b_p)]. Exponentiation on this range gives H_r=1−r(r−1)K/2+O((1+r)^4/j²). Expand the pgf about z=1:
    
    E z^U = sum_r H_r lambda^r (z−1)^r/r!.

The coefficient l¹ norm of (z−1)^r is 2^r. The weighted error sum up to j^(1/4) is O(j^−2) by the exponential series; beyond that point the tail with bounded lambda and polynomial factor in r is smaller than every power of 1/j. Thus the signed pgf is exp(lambda(z−1))[1−(lambda²K/2)(z−1)²], with l¹ coefficient error as claimed. No independence approximation among holes enters the proof.

## Replay and archive transfers

The scalar recurrence sends mass at u to u−1 at rate u/d and leaves it at u otherwise. For an illustrative non-prime schedule d=j,…,j²−1, s=1/(j+1) exactly. At j=32,64,128,256 the values j[P(U=0)−exp(−lambda)] are about −.36417, −.36599, −.36693, −.36740. Subtracting the displayed signed correction first gives j²-scaled residuals −.33168, −.33440, −.33580, −.33651.

- [Named Collatz surplus](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md): correct the distribution before taking the first-hit event. Here the second difference corrects the whole count distribution before reading its zero bin.
- [Private-owner full wheels](https://github.com/eliottcassidy2000/math/blob/ed019a27bf7a6ab722d3e876eab4c928a7f2eb7e/research/gilbreath-full-wheels-general-width-near-half-arity.md): named contacts matter. Above the span, singleton ownership reduces their interactions exactly to exclusion within a single draw.
- [Marked Toda seam](https://github.com/eliottcassidy2000/math/blob/fcfb3abe6798d75e061c01ddf9f88e1b94e99555/research/qft-toda-star-marked-integral-and-coxeter-seams.md): preserve separate correction channels even when the leading coarse statistic agrees; the two terms of K enter additively only after the chosen normalization.
