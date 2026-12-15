# A live packet has two independent triangular parity banks

The [real-prime carry census](https://github.com/eliottcassidy2000/math/blob/4971ca816d0dc5af9ee8c3b280ce77df481b27be/research/gilbreath-prime-tape-live-packet-carry-test.md) tests both the initial packet congruence and the next incoming unit carries. Their parity versions are exactly independent of rank T each in the uniform raw-gap reference. This is a stronger explanation of the finite comparison than assuming independent tail words and independent carries separately. It also identifies exactly what remains nonparity on prime inputs.

Write g_n for the parity of the n-th half-gap in an arbitrary sequence of even gaps. The parity b_n(j) of the right-edge even half-entry at depth j (zero-based) is

    b_n(j)= XOR_(r bit-submask of j) g_(n−r),     0≤j<n.

This follows from the ordinary skew edge recurrence and Pascal parity. In particular the newest parity g_n appears with coefficient one at every depth. Fix an initial row n and cutoff m<n, so its tail has W=n−m positions. For any 1≤T≤W impose two conditions:

1. The initial tail polynomial B has residue 1+z^(W−1) modulo (1+z)^T.
2. The right-edge parities at depth m on rows n+1,…,n+T are all one.

The first condition is T independent affine tests on the past parity vector g_1,…,g_n. Indeed the complete right-edge parity map at row n is triangular with diagonal one in the reversed-coordinate direction: b_n(j) only uses g_(n−r) for r≤j and its coefficient on g_(n−j) is one. Thus all tail bits can vary independently as the past parity vector varies. The T remainder coordinates on the first T tail coefficient positions have full rank (in the ε=1+z basis the first T powers of z have triangular coefficient matrix), and all W tail positions are available.

For the second bank, at row n+i the required b_(n+i)(m) is g_(n+i) plus a known linear combination of parity bits from earlier rows. Given **any** fixed past, these next T tests determine a unique next parity word by forward substitution: solve its newest bit at each step. The map from that fresh parity word to the T carry-parity outcomes is a bijection, not just an asymptotic decorrelation statement. So the combined affine system has rank 2T. For a uniform independent raw parity tape, the first bank has probability 2^(−T), the second has the same conditional probability for *every* past, and the intersection has exactly 4^(−T).

For genuine integer rows the statements so far are only parity tests. If the initial tail is binary and the true entries at the cutoff on the next T rows are each at most one, the second bank gives true unit carries, and the [packet criterion](https://github.com/eliottcassidy2000/math/blob/70ade7a1a7610ac3d21c69952a8474594c8dc342/research/gilbreath-two-endpoint-packet-realizability.md) applies exactly. Conversely each genuine live packet satisfies both parity banks, regardless of any probability model. One cannot condition a uniform raw-gap tape on the binary/carry ceiling and presume the 4^(−T) law survives that conditioning. On actual primes one also cannot presume that the determined fresh parity word is equidistributed given the entire past. This sharp separation shows which bridges the real arithmetic still needs: a bounded integer carry in the *same* frame and a prediction or obstruction for the new prescribed parity word.
