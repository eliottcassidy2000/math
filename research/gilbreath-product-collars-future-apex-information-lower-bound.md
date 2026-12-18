# Two exact products and near-full collars still lose future Gilbreath apices

## An exact one-append collision

The [mandatory-row collision](https://github.com/eliottcassidy2000/math/blob/e8847c7d129d9f3cb0c5506662ddca5158661ffd/research/gilbreath-mandatory-address-first-unsigned-boundary-collision.md) keeps first-hit receipts, whereas [Euler's actual-prime example](https://github.com/eliottcassidy2000/abstract-structures/blob/422d42aef51055ae295514b56192f0d1ac4d4d6f/abstract-concepts/gilbreath-two-collar-actual-prime-exit-alias.md) keeps the old apex but does not impose both exact products. Here is a joint binary-mask example at width 35:
```
A = {1,3,13,19,33,34}
B = {1,4,6,31,33,34}.
```
Both products over factors `4i+2` and `4i+4` agree. Without the common sites `1,33,34`, the common pair is `(58968,71680)`. The first and last three bits coincide individually, so all signed or unsigned edge reads of depth at most two agree on each side. The first positive hit and first strict drop agree on either side: the left edge begins 0,1,0, and the right edge begins 1,0,1. Both old apices are 1. Append the common bit 0 and the new apices are 0 and 1, respectively. In fact width 35 is minimal with first and last three raw bits, exact products, old apex and the differing next apex on the binary model. The replay prunes any site carrying a prime tag unique among the remaining sites on either row: it must be common to the two masks, can be canceled, and never changes a difference of binary apex reads. Then it enumerates the surviving masks and includes the old apex in the fiber key.

## Asymptotic result with almost the entire initial array fixed

For binary tapes of length n, choose any m free raw input addresses, fix the other n−m arbitrarily, and read the exact products of any fixed number of predetermined guarded affine-factor rows. Integer coefficients are fixed and factors are positive and O(n); arbitrary known omissions are allowed. Within some common product fiber, the number of possible words of the next n unsigned apices under the **same all-zero append** is at least
```
2^(m - O(n/log n)).
```
The conclusion remains after any additional reports, including an old apex and any number of auxiliary boundary checks, whose total alphabet is 2^b, by subtracting b from the exponent. Thus a predictive state for those appends must retain at least m−O(n/log n) further binary bits inside one such product fiber. For the two mandatory rows, no restriction to the all-zero suffix is required: every common binary suffix of length n gives an injective vector of n new apices, differing only by known constants in the calculation below.

**Alphabet bound.** For a row a i+c with a fixed nonzero slope and after removing known omitted factors, the exponent of p ranges in an interval of size at most 1+sum_i v_p(a i+c). Primes p≤sqrt(Cn) contribute O(sqrt(n) log n) bits even with the crude bound n log(Cn) on each range. If p>sqrt(Cn) and n is large, it does not divide the fixed slope and each factor contributes at most one. The range size is at most 2+n/p. Group p∈(Cn/2^(j+1), Cn/2^j], j up to the square-root cutoff. Chebyshev's bound gives at most O(n 2^(−j)/log n) primes in that block and O(1+j) bits per exponent. The summable weights (1+j)2^(−j) give O(n/log n). Fixed constant-factor rows cost just O(log n) bits. This is an upper bound even for correlated rows and the entire integer, not a bounded-modulus proxy.

**Prediction is injective.** On binary inputs absolute difference is XOR. For appended depths n+j, j=0,…,n−1, the contribution of the old word is the square Pascal matrix with row j and column i equal to C(n+j,i) mod 2. Vandermonde's convolution factors it as the product of the lower unitriangular matrix with entries C(j,k) and the upper unitriangular matrix with entries C(n,i−k). Hence it is invertible, including at power-of-two lengths. The suffix merely translates the vector of observations. Pigeonhole over exact products and supplementary reports now yields the stated lower bound. For example both end collars may together fix n−C n/log n sites, all other linear-size observations can be absent, and for sufficiently large C a collision still exists. This is an information requirement on the full consecutive predictive vector, not an impossibility for just one future apex at every width.

## Wheel and consecutive-prime scope

Replace bit x by the positive half-gap Q(1+x), where Q is divisible by every prime up to the number of prescribed prime sites and by any desired modulus. Every positive-depth unsigned height is Q times the binary height. All cumulative offsets then lie at one residue for each small prime, so the pattern is admissible: larger primes cannot be filled by fewer offsets. The two full-guard products also fix the total span of the words, since the 2-adic valuation of the first product is their one-count. In the explicit pair this gives a common span, any fixed ordered input-residue word, both old apices Q, and different new apices 0 and Q after the same half-gap Q.

For each such finite admissible pattern separately, Dickson's conjecture implies arbitrarily large exact consecutive-prime realizations: assign a distinct new prime larger than the span to each unlisted offset, and choose the starting progression to make that offset composite without obstructing desired offsets. For all other primes admissibility is unchanged. This is a conditional bridge, not a pair of actual consecutive-prime windows and not a statement about the wall based at prime 2.
