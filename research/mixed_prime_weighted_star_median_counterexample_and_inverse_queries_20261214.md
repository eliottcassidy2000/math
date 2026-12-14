# The cheapest full-denominator center is a parity-constrained median

This extends [the weighted star median rule](https://github.com/eliottcassidy2000/math/blob/8f8e56e06c1d64a9df31213b43573a6fcbbd219d/research/mixed_prime_three_cube_optimum_and_four_cube_full_denominator_20261214.md) and the [controlled-star inverse](https://github.com/eliottcassidy2000/math/blob/72fc23325db4c82a8504aebc281973aed232fbcc/research/mixed_prime_odd_bank_second_prime_center_witness_20261214.md).

## Counterexample to increasing cost

For a bank with s singly shifted sheets, let S be the prime sum, D=2^(s−1), and R(A)=sum(A)−max(A) for a subset of the sheets, with R(empty)=0. Write L(c)=∑_A min(c,R(A)). Then

    C(c)=S+c−L(c)/D,
    C(c+1)−C(c)=1−#{A:R(A)>c}/D.

The second term has divisor D, not 2^s. For an odd bank, q+1 is the first positive center with L(c) odd, but it need not minimize cost among such centers.

For the five sheets (3,5,7,11,13), S=39 and D=16. The sorted residuals (with repetitions written as powers) are

    0^6, 3^4, 5^3, 7^2, 8^3, 10^2, 11,12^2,14,15^2,16,18,19,21,23,26.

At c=6=q+1, L=141 and C=579/16; at c=8, L=177 and C=575/16. Both have full denominator. Moreover #{R>7}=17 and #{R>8}=14, so C decreases strictly through 8 and increases strictly thereafter. Thus c=8 is the unique unrestricted integer minimum and is already eligible. In particular the error is genuinely the wrong optimizing center, not coarse rounding of a suboptimal fractional choice. The result about the first eligible c remains valid.

A useful exact alternative form is C(c)=S−E R+E|R−c|, with uniform random subsets. It proves convexity directly and makes clear why first eligibility and least cost are distinct.

## The star inverse needs only logarithmically many exact probes per prime

The entire cost curve is not necessary. Query C(0)=S and C(1). As all positive residuals are positive integers, C(1)−C(0)=−1+(s+1)/2^(s−1), a strictly decreasing function of s≥1. This recovers s, including singleton banks, under the assumption that the bank is nonempty. If s=1, C(0) is the prime.

For a general bank, use neighboring reads to obtain

    F(c)=D(1−C(c+1)+C(c)) = #{A:R(A)>c}.

Let p_1<…<p_s. For a nonempty subset T of already reconstructed primes with largest index j, its contribution at residual sum(T) occurs s−j times: any later sheet can have supplied the removed maximum. At each stage subtract these known contributions from F(c) at the chosen cutoff c. The resulting function F_unseen(c) is an integer tail count of the unrecovered positive heights. When there is an unrecovered prime among the first s−1, F_unseen(0)>0. The smallest positive c where F_unseen(c)<F_unseen(0) equals the next prime. Any still-unaccounted subset uses an unrecovered prime, so its sum is at least that next prime; the singleton subset using exactly the next prime occurs with positive multiplicity. This predicate is monotone on integers, so binary search on [0,S] locates it. After s−1 stages subtract the recovered primes from S to get the last one. Collisions between subset sums do not affect the monotone test, since their known multiplicities have been removed.

This uses at most 2+2(s−1)ceil(log2(S+1)) exact evaluations, including no need for an a priori largest-prime bound. Observations with certified error strictly less than 1/(2D) can be rounded to the exact cost *after* s or a larger denominator bound is known. The probe count does not assume the subtracted subset tails can be evaluated in polynomial time in the input bit length; a pruned subset-sum dynamic program or exact meet-in-the-middle can evaluate them offline.

This midpoint inverse is for the controlled star observable, not the unrestricted collision spectrum’s [sharp cutoff inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/93b82775eef11552842753c363161bbe2c0cdfae/abstract-concepts/mixed-prime-sheet-bank-inverse-spectrum-cutoff.md).
