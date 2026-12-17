# An all-odd square-sum chord pins the end of the odd run

Extend [Shannon's all-length square-chord classification](https://github.com/eliottcassidy2000/math/blob/7c7238563f286ed72f27eb7f790aecdc49abef71/research/first-42-collatz-square-sum-repeat-word-compression.md). On the shortcut rail with odd move (3x+s)/2, s=±1, take any positive n and a run of m≥1 odd steps. If n and its m-th iterate form a square-sum edge with root z, then the **maximal** number of consecutive odd steps from n is exactly m if z is odd, or m+1 if z is even. In particular no such chord can land two or more odd steps before the end of that run. Combining with the all-length classification, an odd run of length R has at most one outgoing square-sum chord from its first vertex within the run and its first even endpoint; the only possible lengths are the unique multiple of four in {R−1,R}, if one exists.

Proof. The odd affine map multiplies x+s by 3/2 at each step. Hence, with Q_m=3^m+2^m,
```
z²+2s = (n+s)Q_m/2^m.
```
The denominator Q_m is odd and the maximal number of shortcut odd steps is v_2(n+s): indeed n_j+s=3^j(n+s)/2^j, with n_j odd exactly while the right side is even. The exceptional n+s=0 on the minus rail gives n=1 fixed, so no genuine square-sum edge. If z is odd then z²+2s is odd. If z is even then z²+2s≡2 mod4, so its valuation is exactly one. This proves the assertion and distinguishes first crossing from a later meeting.

Conversely for every positive m divisible by four, every local root class for the chord modulo the odd Q_m admits infinitely many positive roots of *each* parity (choose the lift modulo 2Q_m). The formula then gives infinitely many starts with a chord and maximal odd length m, and infinitely many with a chord and maximal odd length m+1, for either rail. The two valuations are sharp. In the interior of a longer all-odd orbit, any square-sum edge with both endpoints along the initial odd segment or its first even successor must end at its last odd vertex or that even successor: apply the theorem at its own earlier endpoint.

Example at m=4: the plus witness 47→242 has square root 17 and exactly four odd steps (v_2(48)=4). The minus witness 33→163 has square root 14 and starts with exactly five odd steps (v_2(32)=5); the chord lands at the last odd vertex, one step before the first even value. These are both ascents. This does not force global Collatz descent or a square-sum Hamiltonian construction.
