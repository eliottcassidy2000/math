# Prime-power Krawtchouk reads reconstruct an odd abelian group without names

Let G be finite abelian of odd order n, S a uniform skew set, and d a uniform nonzero antipodal direction independent of S. Let N=|S∩(S+d)| and M=(n−3)/2. Define K_j(t)=[r^j](1−r)^t(1+r)^(M−t). If n is given, just the expectation of K_j(N) at each proper prime power j>1 dividing n determines the isomorphism type of G. These are unmarked scalar expectations of one-direction samples, not cubic tensor entries, and some require high moment order.

## Triangular recovery

For a direction of order l set h_l=(n/l−1)/2. The [fixed direction histogram](https://github.com/eliottcassidy2000/math/commit/81a8ef9db9ce202025944107a1ac54d08437492c) gives by z=(1−r)/(1+r)

    E[(1−r)^N (1+r)^(M−N) | ord(d)=l] = (1−r^l)^h_l.

Indeed the central bit choices give ordinary binomial factors, the paired coset bits give the odd-conditioned binomial factors, and the normalization by (1+r)^M cancels the unconditioned common factor. For a generator h_n=0, with transformed law 1.

Let a_l denote the number of antipodal directions of order l. Multiply E[K_j(N)] by (n−1)/2 to convert the average to a direction sum W_j. At j=p^b,

    W_(p^b) = −h_(p^b) a_(p^b)
              + Σ_(1≤i<b) a_(p^i) (−1)^(p^(b−i)) binom(h_(p^i),p^(b−i)).

No composite order involving another prime divides p^b; no lookup from a different prime is needed. The diagonal is nonzero at every proper p^b dividing n, whether or not that order actually occurs. Recover these a_(p^b) in increasing b. If n itself is a prime power, recover a_n from the known number of directions minus the lower-order total. The trivial group needs no reads.

The number of elements killed by p^b is 1+2Σ_(i≤b) a_(p^i). Its base-p logarithm is Σ_r min(b,e_r), with e_r the elementary cyclic factor exponents of the p-primary subgroup. Successive differences count the factors of exponent at least b, determining the primary factors and then G.

Thus for known n at most Ω(n) scalar averages suffice (one fewer for a prime power), but this statement counts exact pooled statistics, not physical samples or oracle query complexity. Numeric reads for n=27, writing W_3,W_9 in that order, are (−4,−7) for C27, (−16,−25) for C9×C3, and (−52,−52) for C3³. Exhausted all skew sets in eight groups through order 27 to compare 12 statistic values with the coefficient formula. This is an alternative to [the labeled cubic Kummer reconstruction](https://github.com/eliottcassidy2000/each-problem/commit/aea41024f09361874e22d8221d2197787a04a56b): fewer statistics, but not a sparse cubic query algorithm and no recovery of the direction names or individual set.

The [Plasma conditional-bit tests](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p03_long_parity_words/joint_digits.tex#L771-L815) make a finite observer effective by enumerating parameter residues and solving rational linear programs, with the existence of a sufficient length proved by compactness. Here the sufficient indices are explicit by divisibility. This comparison does not transfer a result to Collatz trajectories.
