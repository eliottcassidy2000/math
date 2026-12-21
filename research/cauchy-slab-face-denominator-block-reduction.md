# Exact prime-power block reduction for slab face denominators

This extends [Hadamard's sharp dyadic missing-coordinate cutoff](https://github.com/eliottcassidy2000/math/blob/91e7a96bcb84344debff64238b5a92d95667e5a0/research/hadamard-even-slab-sharp-dyadic-face-cutoff-boolean-gauges.md) and [Hardy's all-face sieve](https://github.com/eliottcassidy2000/math/blob/43cbf685822b7bbbbcb06f4b63ecc4d9aa11d26c/research/hardy-slab-pure-higher-sign-gauges-all-face-sieve.md). It gives the exact first bad degree on an arbitrary face, for every prime, rather than only a safe initial window. It does not exclude the surviving quintic candidates.

Fix a prime p, write Q=p^a with a≥1, and take any w-of-N face with N=Qu−1 and w=Qt+s, 0≤s<Q. The normalized degree-j monomial mean is M_j=binom(w,j)/binom(N,j), or zero if j>w. Write j=Qb+c, 0≤c<Q. Then

    v_p(M_j) ≥ v_p(binom(t,b)/binom(u−1,b)),
    with equality at c=0.

This is a block minimum, not a claim that all moments in the block agree. In particular the first denominator divisible by p occurs at exactly Q times the first bad degree of the reduced t-of-(u−1) face. If there is no such reduced degree, the original functional is p-integral at every degree, regardless of s. At precision d it suffices and is necessary to check the reduced moments through floor(d/Q).

## Borrow proof

Use Kummer's valuation in the subtraction of the lower argument from the upper one. In N−j, the low a digits of N are all p−1. They generate no borrow, so the denominator valuation is precisely v_p(binom(u−1,b)), for every c. In w−j, the high subtraction starts with an incoming borrow iff c>s. For fixed high digits, extra incoming borrow can only increase—not decrease—the number of outgoing borrows: digit by digit, the next borrow indicator is increasing in the incoming bit. Low digits may supply additional borrow counts as well. At c=0 the lower part creates no borrows, so the lower bound is attained. This handles all j≤w including the final partial block.

When s=0, one can read the full within-block profile from binom(w,j)=(w/j)binom(w−1,j−1). For c>0 it is

    v_p(M_(Qb+c)) =
        a−v_p(c)+v_p(t)+v_p(binom(t−1,b)/binom(u−1,b)).

Here w−1 has all low digits p−1, and v_p(j)=v_p(c). The boundary value has the separate formula above. This is the exact all-prime version of the within-window valuation calculation.

## Two short tests and the Boolean consequence

For the marked dyadic face w=m=Qt and N=2m−1, take Q to be the exact two-part so t is odd. The reduced first mean is t/(2t−1), a unit. When t>1 the second is t/[2(2t−1)], with valuation −1. Thus the first bad degree is exactly 2Q and contributes one factor of two; when t=1 there is no bad degree. This recovers the earlier marked-face cutoff without checking each monomial.

For a nonbalanced example, on 17-of-27 take Q=4 at p=2. The reduced face is 4-of-6, with nonconstant means 2/3,2/5,1/5,1/15, all 2-integral. Thus all degrees on 17-of-27 have 2-integral means, not just the first three assured by the low-digit argument. This face can be obtained in the 17-of-34 slice by naming seven omissions; for pure degrees >7 the Boolean indicator must average 1/2 there, giving a contradiction by its integral polynomial representative. No claim that another face could not already prove that exclusion.

Checked 929,083 arbitrary-residue moments and 216,648 all-multiple moments for p=2,3,5,7,11 using independent factorial and digit valuation calculations. The block argument proves the result for all primes and widths.

The [Lucas-mask parity register](https://github.com/eliottcassidy2000/math/blob/40e08a9baea089e9130489f0d047c499b7e96015/research/cauchy-gilbreath-shifted-lucas-free-run-fourier-bound.md) also separates low binary constraints from outgoing carry, but its Fourier bound is not a binomial valuation. The [Moore 125 checksum](https://github.com/eliottcassidy2000/math/blob/79386957ef5601f30ff9fbcfce952df671b67837/research/cauchy-moore-five-adic-global-sum-and-port-checksum.md) is another proof that factoring out an integral mass preserves a deeper read; here the compressed register is the actual high-digit face, not an eigenlattice quotient. The [original 2-adic indicator argument](https://github.com/eliottcassidy2000/math/blob/24dd7ac333f4a25b9fedf2c0fed39de349c4f9c2/research/littlewood-shifted-two-adic-face-higher-boolean-gauge-cutoffs.md) supplies the integral representative and says when a face has the required mean 1/2.
