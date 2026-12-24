# Earliest positive rational free-word collision at every denominator order

[Heraclitus](https://github.com/eliottcassidy2000/each-problem/commit/1ea38f6dd0101c8b37ddb5636d2af88db42a85b5) proved the universal no-collision cutoff and attained its first eligible length at every dyadic denominator order. The first eligible length is in fact attained for EVERY integer order L≥1:

    n = bitlength(6·3^L−4·2^L).

Here order means ord_C(3), with C the prime-to-3 part of the input's reduced denominator, and order 1 if C=1. This is existential in the input and does not classify every denominator or earliest collisions with a prescribed 3-part.

## A primitive divisor survives one of two neighboring words

Put A=3^(L+1)−2^(L+1), m=bitlength(A), so n=m+1, and N=2^m−A. The first word has one 1 at position m (zero-indexed). The second starts with L+1 ones, followed by zeros. Their positive collision is N/[3(3^L−1)]. Move only the last 1 of the second word from position L to L+1. This is legal since m≥L+1 and changes its offset numerator by exactly 2^L; the new root is (N−2^L)/[3(3^L−1)]. Below we certify N>2^L, so both roots are positive at the very same length.

For L≥3, [Bang–Zsigmondy](https://zenodo.org/records/2131326) supplies an odd prime P of exact order L dividing 3^L−1 (the base-2, exponent-6 exception does not apply). It cannot divide both numerators, whose difference is a power of 2. Choose the root whose numerator is not divisible by P. Its prime-to-3 denominator retains P and divides 3^L−1, so its order is exactly L. L=1,2 follow from the dyadic witnesses in Heraclitus's note. The universal exclusion in that note applies below n, so this proves sharpness rather than merely a construction at some nearby length. It need not always be the unshifted witness that preserves order; an exact audit through L=1500 did find that the unshifted witness preserves it throughout that finite range.

## The second witness is positive for all L

If N≤2^L, then with q=L+1,

    2^L ≤ 3^q−2^m < 2^(L+1),  2^m > 3^q/2,  m≤2L+3.

By [Theorem 12.2.1, the explicit Matveev specialization](https://maths.dur.ac.uk/users/herbert.gangl/ch.pdf#page=435), (e m)^(-5.87·10^8) is a strict lower bound for (3^q−2^m)/2^m, which in turn is less than (4/3)(2/3)^L. At L=10^12, L log(3/2) is already >4·10^11, while 5.87·10^8(1+log(2L+3))+log(4/3) is <1.9·10^10. The first grows faster thereafter by differentiation. This excludes L≥10^12.

For 100≤L<10^12, the assumption gives |m−q log₂3|<2(2/3)^L<10^(-16) and also <1/(2q). Legendre's criterion makes reduced m/q a convergent. Reducing can only decrease this absolute residual. Exact rational interval arithmetic gives residual >10^(-15) for every convergent with denominator ≤10^12+1. For reproducibility: evaluate log 2 and log 3 as twice the atanh series with x=1/3 and 1/2, respectively. With scale 10^60, sum the floor of the first 128 scaled terms and add 129 for the upper endpoint (the tail after 128 terms is less than one scale unit). Divide the resulting intervals. Both endpoints give the same successive continued-fraction floor sequence through:

    1,1,1,2,2,3,1,5,2,23,2,2,1,1,55,1,4,3,1,1,15,1,9,2,5,7.

The last two convergents are 1193652440098/753110839881 and 8573543875303/5409303924479; the latter exceeds the cap. One can test each earlier residual against both original rational endpoints by integer cross multiplication; their signs agree and every magnitude exceeds 10^(-15). Finally L=1,…,99 pass N>2^L by direct exact integer powers and bit lengths. Thus the second witness always exists at the first length.

## Archive splices

* [First crossing vs fixed-time orbit sparsity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-first-crossing-vs-fixed-time-orbit-sparsity.md): proving a first time is stronger than producing a later crossing. The log-gap certificate is what prevents losing a rung here.
* [Convergent shells and exponent carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/convergent-shell-reversed-rotation-and-exponent-carry.md): the same log₂3 chart orders two exponent directions, but this application is a deterministic exclusion, not a phase distribution.
* [Cyclotomic clock cut and denominator towers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cyclotomic-clock-cut-exact-denominator-towers.md): the observed denominator can lose a clock after cancellation. Here one primitive odd factor certifies that the clock survives the single-bit displacement.
* Read [Plasma word_values L541–603](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/word_values.tex#L541-L603), including bounds away from the transition and two different lengths. The result above is about free-word collisions, not the distinction between actual reaching, periodic, and escaping starts.
