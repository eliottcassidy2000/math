# A coherent rail sign produces an actual Fermat factor

Keep the marked offset equation b²=2Mh−h²+1 for 1≤h≤M, b>0, and the two-sided rail requirement D=4^j3^k | h. There are two distinct comparisons: the sign of b modulo each prime-power factor of h, and the signs of the two square targets at the *neighbor* primes. A common sign yields a factor and a substantially smaller search region; the mixed signs are not artificial.

## Same sign on the offset: exact factor and actual height fence

Suppose b≡ε mod h for one ε∈{−1,1}, and put b=Lh+ε. Expanding the square and canceling h gives the exact identity
```
 h(L²+1)=2(M−εL).
```
Consequently L≡εM mod D/gcd(D,2). Also d=(L²+1)/gcd(2,L²+1) divides M−εL, so d divides M²+1. This is a proper factor, not merely a local quadratic-residue test, when M=2^(2^(n−1)), n≥2, and h is nontrivial. Indeed h=1 is impossible because 2M is nonsquare; L=0 would force h=2M; L=1 gives only the swapped trivial offset h=M−1. For h≥2 the bound L≤sqrt(M−3/4)+1/2<M gives 1<d<M²+1 at all other offsets. For a given d the only possible L are the positive square roots of d−1 or 2d−1, with the corresponding parity; each admits at most one ε because gcd(L,d)=1 and d is odd. Thus at most two such offsets come from each proper divisor.

Every prime divisor q of Fermat F_n=M²+1 is 1 modulo 2^(n+2). In detail ord_q(2)=2^(n+1); this implies q≡1 mod8 for n≥2, so 2 is a quadratic residue and its order also divides (q−1)/2. Therefore the displayed d has the same required congruence. At an even h, L is even and 2^ceil((n+2)/2) divides L; the identity also gives v₂(h)=1+v₂(L) since L<M. Hence
```
h ≤ 4M/2^(n+2)                       (even h).
```
At odd h, L is odd and L²≡1 mod 2^(n+3). This implies L≡±1 mod 2^(n+2) (one of L−1,L+1 has valuation one), so the nontrivial L≥2^(n+2)−1 gives
```
h ≤ 4M/(2^(n+2)−1)^2                 (odd h).
```
These are unconditional on the common-sign branch. They do not prove that an actual distinct Fermat orientation has a common sign.

There is also an exact bounded-window refinement at *either* sign. For A≤h≤A+H≤M the monotone function L(h)=(sqrt(2Mh−h²+1)−ε)/h has derivative [ε−(Mh+1)/b]/h², of magnitude ≤3√M h^(−3/2), using b²≥Mh. Hence per sign the number of rail offsets is O(1+√M H/(D A^(3/2))), by counting the admissible L in their one residue class mod D/gcd(D,2). This can be combined by taking the minimum with the all-sign window bound; it must not be applied to a mixed-sign offset.

**Actual mixed examples.** At M=65536, h=3272 and b=20449 solve the exact equation. Here h=8·409 and b is +1 mod 8, −1 mod 409. The other nontrivial orientation h=45087,b=62264 is −1 at 3,7 and +1 at 19,113. Thus even a literal Fermat rung with a known second orientation need not supply a coherent offset in the named chart. The trivial h=M−1 has b=M and common sign +.

## Same sign across neighbor primes: exact repair cost

For an odd W coprime to S, at q^e∥W the test b²=±2S² admits both signs for q≡1 mod8, only − for q≡3, neither for q≡5, and only + for q≡7. Every allowed sign has exactly two roots at all depths by Hensel; prime powers affect the deletion price, not the number of roots for a fixed sign. Without class 5, the count of mixed-sign CRT solutions with a sign recorded at every prime is 2^(ω(W)+number of class-1 primes). A common sign exists iff classes 3 and 7 are not both present. If deleting whole prime-power factors is the allowed repair, the exact logarithmic modulus cost is
```
sum_(q≡5) e log q + min(sum_(q≡3) e log q, sum_(q≡7) e log q).
```
Each proposed global sign forces precisely the deletions counted in its corresponding term; the surviving local roots then glue by CRT. At 21 the two forces are genuinely opposite. At 441 both signed Jacobi symbols are +1, but neither common sign is possible: the two separate obstructions at the prime powers survive squaring the modulus.

This neighbor-sign repair is distinct from the common sign in b modulo h in the first section; it cannot force that sign. Archive inputs: [the named Farey rail and Fermat spine](https://github.com/eliottcassidy2000/math/commit/e0236d32d9b4a9067b0e0355857d8ee9ed4731b2), [four-port depth checks](https://github.com/eliottcassidy2000/math/commit/9891eb24e468b0fe3409811ab2de65eb3a561474), and [the marked Witt lattice comparison](https://github.com/eliottcassidy2000/math/commit/48032685325f0119812e67ac712f9f31404d3c3f) preserve labeled local data rather than just their aggregate signs.
