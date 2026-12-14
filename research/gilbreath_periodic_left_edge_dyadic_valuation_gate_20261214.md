# A logarithmic-height decision for periodic Gilbreath traps

This combines [Euler's divisibility-by-three repairs](https://github.com/eliottcassidy2000/abstract-structures/commit/6e0fcfc0303f13cd70dda9e8c17ca0076bdb7198) and the [parity-locked repair](https://github.com/eliottcassidy2000/math/commit/be9249f3e5f0701c911b9004f1f89f84ea3f38b4). One need not enumerate a nonlinear orbit to decide whether the left edge of a repaired periodic tape stays nonbinary infinitely often.

**Theorem.** Let a periodic nonnegative integer tape have period m (not necessarily least), max entry B, and all values divisible by c>0. Write m=N u, where N is a power of two and u is odd. There is an exact valuation test in at most \(N(1+\lfloor\log_2(B/c)\rfloor)\) iterations when B≥c. It certifies either an identically zero row by that depth, or an eternal surviving modulo-2 component at a known valuation. In the latter case **every column**, after the transient, sees an entry at least c·2^j in every run of m−N observations, for the level j delivered by the test. If m=N, the first alternative holds.

Divide the row by c. Whenever the current divisibility level is 2^j, write b for the parity row at that scale, and S for cyclic shift. Modulo two the fold is D=1+S; this is the K4 XOR comparison with the active scale registered. Since \(D^N=1+S^N\), exactly two possibilities occur:

1. If \(S^N b=b\), do N ordinary difference steps. The row is now even, so halve it and continue at the next valuation. Heights never grow, so there are at most \(1+\lfloor\log_2(B/c)\rfloor\) such rounds. It is also valid to stop earlier when an inspected row is zero.
2. Otherwise \(D^N b\ne0\) and lies in the invertible summand of D. Indeed its characteristic polynomial is \((y+1)^m-1=((y+1)^u-1)^N\) over \(\mathbb F_2\); y has multiplicity exactly N since u is odd. On the invertible summand the complementary characteristic polynomial has degree m−N. A fixed column read of \(D^t b\) therefore obeys a recurrence of that order, after the N-step transient. A string of m−N zeros would make all future reads zero. But m consecutive zero reads force the entire row zero: expanding \((1+S)^i\) for i=0,…,m−1 recovers the initial cyclic bits successively with leading coefficient one. This contradicts survival. A parity one at this level gives the stated integer lower bound.

The observation length m−N is sharp for general scaled parity inputs: on the m−N-dimensional invertible summand the first m−N observation map is injective by the same argument; imposing m−N−1 zeros leaves a nonzero solution, whose next output is one. This is observability of the marked column, not an estimate of prime gaps.

## Applying the test to optimal repair tapes

For Euler’s cap-27 and cap-48 repairs the period bounds are respectively 15 and 12: take the following strings of divided-by-three parities, starting at the marked first site.

```
m=15, N=1, first shift mismatch index 1: 001001001001001
m=12, N=4, first shift mismatch index 1: 001001000001
m=24, N=8, first shift mismatch index 0: 001001001001001001001001
```

Each already fails the shift-N equality at j=0. Thus the cap-48 optimizer guarantees a hit ≥3 in **every eight consecutive left-edge observations after four steps**, and every other column has the same guarantee. No period-12 nonlinear replay is needed. The stricter cap-69 parity-preserving optimizer makes two of three columns hot on each row, a different uniform spatial guarantee. The cap-27 price optimizer gives the simple period-three bit pattern and hence sharper bounds than the general m−N estimate.

This also separates finite-wheel geometry from the prime issue: the test is exact for every periodic seam repair, at arbitrary height, but does not say that a periodic tape is globally prime-admissible or is a prefix of the actual prime-3 array.
