# Exact flip spectra for native binary and ternary pivot clocks

The [dyadic Gray lookahead theorem](https://github.com/eliottcassidy2000/math/blob/c6a40d5fa5564e4cb1584af88dd01415c599b0b8/05-knowledge/results/hadamard_rule30_gray_pivot_prefix_budget_20261211.md) recodes a pivot clock. Before recoding, one can count exactly how much freedom a native clock has. The right object is a walk in the symmetric group with an imposed cyclic endpoint. This applies also to each digit of the [mixed-radix odometer](https://github.com/eliottcassidy2000/math/blob/c0e6e331e146b3cc567dd7ee2b268e8acd40f3a1/05-knowledge/results/gauss_one_sided_permutative_mixed_radix_odometer_20261211.md); it is a classification of allowable readouts, not a statistical claim about the particular Rule 30 rule.

Let N be the preceding period and q the new radix. A new pivot must take each of its q values exactly once on the q times above every fixed previous address modulo N. Its period is qN. Write its layout as v(r+Na)=pi_r(a) with 0<=r<N, 0<=a<q, and pi_r a permutation of q symbols. Let sigma be the q-cycle on a. Its number J of flips on a full period, including the return, is exactly

    J = sum_(0<=r<N−1) dist(pi_r,pi_(r+1)) + dist(pi_(N−1),pi_0 sigma),

where dist counts coordinates at which two permutations differ. The last term accounts for the wrap r=N−1→0, which advances a by one. This is a weighted N-step walk from the identity to sigma after dividing by pi_0, with each increment charged its number of moved symbols.

## Exact counting and support for q=2 or 3

For q=2 the generating polynomial over all native layouts is

    M_(2,N)(x) = (1+x²)^N − (1−x²)^N.

In particular J takes exactly the values 2 mod 4 between 2 and 2N. Every transposition step moves two symbols, and an odd number is needed to reach sigma; the initial permutation gives the extra factor two.

For q=3 the corresponding polynomial is

    M_(3,N)(x) = (1+3x²+2x³)^N + (1−3x²+2x³)^N −2(1−x³)^N.

One derivation is central convolution on S_3: identity, transpositions and 3-cycles have weights 1,x²,x³. On the trivial, sign and two-dimensional standard representations the central eigenvalues are the three parenthesized polynomials. At a 3-cycle their characters are 1,1,−1 respectively, and multiplying the convolution coefficient by the six possible initial permutations gives the formula. Equivalently the same result follows by tracking class coefficients on the three conjugacy classes.

The ternary support is exactly

    J = 4r+3b,   r,b>=0,   2r+b<=N,   (r,b)!=(0,0).

There must be an even total number 2r of transposition steps, since the endpoint is even; the other b nonidentity steps are 3-cycles. Conversely if b>0, pair off the transpositions and choose the 3-cycles to have the desired product (two inverse 3-cycles give the forward one; remaining pairs cancel). If b=0 and r>0, two transpositions form the desired 3-cycle and any extras cancel in pairs. This proves the support without assuming cancellation behavior in the generating polynomial. Unlike binary even-N pivots, a ternary pivot can flip at every single time step.

## All minimum-flip layouts and whole-clock spectra

For any radix q, each output must visit all q symbols, so its cyclic word has at least q transitions. Equality holds exactly when each symbol occupies one contiguous cyclic run. Every symbol appears N times by the pivot address constraint, so each run has length N. Conversely such runs automatically satisfy the address constraint, since shifting by N visits the runs in order. There are N·q! layouts achieving the minimum: choose a common boundary residue mod N and a cyclic sequence read from its representative in [0,N−1]. If the output at time zero is fixed, divide by q. Consequently for radices q_j with N_0=1 and N_j=product of the first j radices, the minimum native whole-clock flip count is

    sum_j q_j N_k/N_j = N_k sum_j 1/N_(j−1).

All minimizing layouts choose those independently. For pure binary this is 2(2^k−1), the previous lower bound, and the phases of the equal-length runs give the full equality classification. For a mixed binary/ternary clock the count generating polynomial of total flips is the product of M_(q_j,N_(j−1))(x^(N_k/N_j)): the pivot layouts are independently selectable at each level. This also yields the exact whole-clock spectrum, not just individual coordinate bounds.

A uniform random admissible layout has mean N(q−1) flips at a given pivot when N>=2 (each neighboring pair of permutations, including the shifted last pair, is uniform independent). For q=2 this is a flip fraction of one half, in contrast to the observed near-three-quarters fraction at late native Rule 30 pivots; the combinatorial count alone does not predict that physical statistic.

Exact check: all 56,112 binary and ternary layouts for N=1 through 6 agree coefficient-by-coefficient with the generating polynomials.
