# Sieve all short gaps, not just twins

For every sufficiently large A, write Y=A^(21/40). There is an absolute H* such that, uniformly for integer H>=H*, a positive proportion of consecutive-prime gaps internal to (A,A+Y] are **not** 2 modulo 2H. Thus the hypothetical three-loss plateau cannot contain this whole window, without any hypothesis relating H to log A. This is asymptotic, not a numerical endpoint cutoff.

[Baker–Harman–Pintz, p. 562](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31) gives at least 0.09 Y/log A primes, so at least 0.08 Y/log A internal gaps once A is large. Put D=50 log A. At most Y/D=0.02 Y/log A gaps can exceed D, by disjointness of their interiors. This guarantees at least 0.06 Y/log A gaps of length at most D.

The [uniform short-interval two-form Selberg bound, Lemma 3.2](https://arxiv.org/pdf/2602.14368#page=5) bounds the number of prime pairs at separation d>0 by O(Y S(d)/log²Y+1), where S(d) is the twin singular series for shift d. Count prime pairs (not necessarily consecutive) over d=2(1+Ht)<=D. Let K be the size of this progression, so K<=1+D/(2H). For odd squarefree b put g(b)=product over primes p|b of 1/(p-2), with g(1)=1, and put g=0 otherwise. Apart from the fixed twin constant, S(2m)=sum_{b|m}g(b). If gcd(b,H)>1 the divisor never occurs because m=1+Ht. Otherwise there is one root class modulo b and at most K/b+1 visits. Hence
`sum_{t<K} S(2(1+Ht)) << K + log(2D)`,
using convergence of sum g(b)/b and sum_{b<=D}g(b)<<log(2D). For the latter, the Euler product up to D differs by a bounded factor from product (1-1/p)^(-1): (1+1/(p-2))(1-1/p)=1+1/(p(p-2)) for p>2.

After dividing by Y/log A the total short compatible gap bound is O(1/H + loglog A/log A), uniformly for all H. Take H* sufficiently large and then A sufficiently large so that this is below 0.03. At least 0.03 Y/log A internal gaps must be incompatible. This proof needs no roughness, synchronization, twin-gap asymptotic or short-interval prime count in individual residue classes.

If a three-loss plateau of L gaps starts at A and H>=H*, its span is less than A^(21/40) for large A. Applying the elementary disjoint twin-pair bound yields A > [2(H+2) floor(L/2)]^(40/21). The endpoint is still allowed to be arbitrarily large relative to H; this is not global exclusion. To make H* numerical, one would need an explicit pair-sieve constant (and the lower-prime-count threshold) rather than the big-O used here.
