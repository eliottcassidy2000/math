# The first three damage bits at a surviving Rule 30 shield

Condition on the [first-column ambiguity event](https://github.com/eliottcassidy2000/math/commit/e541769c579315bc5ce7db7589aa3df94a357391) A_w(r), and run two Rule 30 rows that differ only at the unknown bit r+1. At depth w, read their discrepancy beginning with the extreme left position it can reach, then the two sites immediately to its right.

For w>=2 the three-bit discrepancy is 101 with probability 1−3*2^(−w−1). Each of 100, 110, and 111 occurs with probability 2^(−w−1). Thus the first inner position almost certainly heals, while the *next* position almost certainly retains the difference. This is conditional on extremal survival rather than a statement about an unconditioned damage cone.

**Proof.** In right-end light-cone coordinates let (a_t,b_t,c_t) be the three forward bits starting at the extreme, and use primes for the row with initial a'_0=1 instead of a_0=0. The left boundary at endpoint r remains zero throughout the relevant times. Extreme survival means a'_t=1−a_t. Its update is a_(t+1)=a_t XOR B_t(r−1), and the drivers are independent fair conditional on A_w by the gate pivot proof. Therefore a_1,...,a_(w−1) are independent fair, independent of the two common outside bits b_0,c_0. The two inner recursions in either row are

    b_(t+1)=a_t OR b_t,
    c_(t+1)=a_t XOR (b_t OR c_t).

If b_0=1, both b columns stay one and the next c columns disagree automatically. If b_0=0, the primed b becomes one immediately and the unprimed b does not become one until the first 1 at some tau>=1 in the sequence a. When tau<=w−2, both b columns are one in time to give discrepancy 101. If tau=w−1, the b disagreement has just healed and the c disagreement is the original fair c_0. If no such 1 occurs before w, the b disagreement remains and the c disagreement is again c_0. The last two cases, including b_0=0, each have probability 2^(−w). Splitting each by c_0 proves the law.

For any larger fixed front width, keep the same fair a_t driver and its complement and evolve only that many right columns by the light-cone recursion. This gives an exact finite two-row transfer for all finite-horizon damage marks without scanning all 2w original input bits. The argument does not assume independence among the downstream columns.
