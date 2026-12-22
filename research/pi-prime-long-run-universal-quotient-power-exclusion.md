# Universal multiplier exclusion from long monochromatic digit runs

22 December 2026. A quantifier-strengthening of the seminar's first-exit and fixed-tape Benford results: the exceptional multipliers are contained in *one fixed thin set*, simultaneously for every eligible tape.

Let K={1+sum_{j>=1} b_j 10^(-j): b_j in {0,1}} and R=K/K. Let C be the class of real x whose decimal expansion is eventually 6/7, is not eventually constant, and contains arbitrarily long runs of at least one of those two digits.

**Theorem.** If x is ANY member of C and M is a positive integer for which Mx eventually has only digits 6/7, then M belongs to

    U = {10^j z/y : j>=0 integer, y,z in K}.

Consequently the number of integers M<=X that can work for even ONE member of C is at most (16/3) X^(log_10 4). For every fixed integer A>1 not a power of 10, the set of exponents k for which A^k can work for even ONE member of C has natural density zero, in fact upper Banach density zero. The excluded powers are universal, not dependent on the particular tape. Along every q-consecutive interval, with q a denominator of a convergent to log_10 A, at most 12 q^(log_10 4) powers can be exceptional. The universal exponent 2 log_10 2 rather than log_10 2 is the cost of eliminating the input exit register.

Proof. Suppose there are arbitrarily long runs of six, and choose an arbitrarily late run of N sixes followed by a seven (such a finite exit exists since the tape is not eventually constant). Shift the input to the beginning of that run. Its fractional part is 2/3 + 10^(-N-1)y with y in K. Choose N sufficiently large compared to the fixed M that M*10^(-N-1)y is arbitrarily small. Fractional part after multiplication must belong to [2/3,7/9]. Unless M=1 mod 3 the baseline frac(2M/3) is 0 or 1/3, which is impossible for large N. Thus the output fractional part is exactly 2/3+M*10^(-N-1)y. Subtracting 2/3 leaves a positive binary-digit fraction; its first one gives 10^(-l)z with l>=1 and z in K. Therefore M=10^(N+1-l) z/y.

If arbitrarily long sevens occur instead, subtract the input suffix from 7/9. A long run is followed by six and its suffix is 7/9-10^(-N-1)y. For large N the baseline frac(7M/9) must be an endpoint of [2/3,7/9]; the lower endpoint cannot work, since the perturbation is negative. The upper endpoint requires M=1 mod 9. The output deficit below 7/9 has binary digits, giving the identical quotient condition. If both symbols have long runs, the stronger baseline congruence M=1 mod9 is necessary. Since .9<=z/y<=10/9 and M>=1, the integer j cannot be negative.

Integer count: K can be covered by 2^n closed intervals of length 10^(-n)/9, all inside [1,10/9]. For every pair of intervals the quotient interval has length <=(1+10/9)10^(-n)/9 <10^(-n). For fixed j use n=j; each quotient interval scaled by 10^j then contains at most one integer, and there are at most 4^j pairs. If M<=X and r=floor(log_10 X), j<=r+1. Summing from j=0 through r+1 yields (4^(r+2)-1)/3 <(16/3)X^(log_10 4). This is a universal count over the union of all possible tapes, rather than a bound for one tape.

Power count: Let D=log_10 K-log_10 K mod 1, a compact subset of the circle. It is covered by 4^n intervals of length <=2*10^(-n)/(9 ln10); hence D has measure zero. The necessary condition is {k log_10 A} in D. The rotation is irrational because A integer and A^q=10^p would imply A is itself a power of ten by unique prime factorization. Weyl equidistribution (geometric exponential sums) gives zero density for visits to a fixed compact null set. More quantitatively at convergent denominator q the q rotation points starting at arbitrary k are within 1/q of a shifted uniform q-grid, since |alpha-p/q|<1/q^2. Choose n=ceil(log_10 q). Each cover interval, expanded on both ends by 1/q, has length <2.1/q and contains at most three grid points; hence at most 3*4^n <=12 q^(log_10 4) exceptional exponents. Partition a sufficiently long arbitrary interval into q-blocks and a remainder; taking arbitrarily large convergent denominators proves zero upper Banach density.

For an explicit coarse universal test, no multiplier with decimal mantissa strictly between 10/9 and 9 is in U. The fractal covering strengthens this to asymptotic density one on both integer and logarithmic power axes.

**Actual prime half-gap tape.** Put u_i=((p_(i+1)-p_i)/2) mod2 starting at odd primes and x=. (6+u_1)(6+u_2)... . [Shiu, Strings of Congruent Primes (2000)](https://doi.org/10.1112/S0024610799007863) provides arbitrarily long runs of consecutive primes in one residue class mod4, hence arbitrarily long zero runs in u. Both reduced prime classes mod4 contain infinitely many primes, so u has infinitely many ones. Thus all the universal exclusions apply to this specific tape. No comparison with pi has been assumed.

## Distinction from fixed-tape result

The contemporaneous fixed-tape result selects a single limiting first-exit y, then requires the phase to lie in log K-log y. At convergent blocks it gains exponent log_10 2. That is stronger when the underlying tape is known, but our quotient set D does not depend on *which tape* passes. In symbols: the union over x in C of its preserving power set still has density zero. This does not follow by taking the union of uncountably many density-zero sets. The joint quotient-cover proof is essential.

## Archive translations

* [Mersenne-mantissa rays and perfect-number neighbors](https://github.com/eliottcassidy2000/math/commit/328a48e6ce71af7166f4b17907691d8a80050668): distinguish a normalized odd mantissa from its dyadic padding. The quotient construction uses the decimal counterpart, without treating numerical echoes as implications.
* [September Collatz crossings and two-place phase clock](https://github.com/eliottcassidy2000/math/commit/c647f499b57cd2f7aab98916c2c28bee7faec24e): the normalized phase separates from the height. Here it is exactly rotation by log A, with no dynamical error correction.
* [June LRC multiplicative torus boundary](https://github.com/eliottcassidy2000/math/commit/b5c6d08d42f24bfdf117d78bf7d1e3538b0f7753): a complement of a covering obstruction is reached via torus rotation. Here the forbidden complement is even full measure, and the quotient of two marked digit sets is compact.

This is an analytic restriction on possible tests, not a proof that pi itself leaves 6/7 or that its runs are unbounded.