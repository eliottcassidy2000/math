# Rule 30: a zero-run test immediately after a dyadic period promotion

This treats the ordinary right-moving history graph used in [the rooted census through temporal divisor 128](https://github.com/eliottcassidy2000/math/commit/a467f0ec8237dd6b9037970e45f403d92635be66), not the reset rule or the center column. Write Dv(t)=v(t+1) XOR v(t). Consider consecutive p-periodic columns a,b, where p≥2 is a power of two and a OR b has odd weight over p ticks. Then the next column v has exact period 2p and v(t+p)=1−v(t).

List the p cyclic zero times z_0,…,z_(p−1) of v, and let m_j count the ones between z_j and the next zero (including wraparound). Define the mismatch
```
η_j = b(z_j) XOR (m_j mod 2).
```
The integer run lengths refer to the marked temporal order, not just a rotation-invariant histogram.

**Exact two-step test.**
- The following column w exists at period 2p iff the weight of b over p ticks is even, equivalently XOR_j η_j=0. Otherwise it is forced to period 4p.
- If w exists at 2p, it has exact period 2p and is **not** half-period complementary. The next column u exists at 2p iff XOR over the even-indexed zero runs of η_j is zero. This test does not depend on which complementary solution w is chosen, or on which zero is marked first.
- If both parity tests pass and η is nonzero, both w choices force any periodic u to have exact period 2p. If η is identically zero, exactly one choice of w permits the return to period two; the other still leads to exact period 2p.

## Proof

The cyclic integral of a p-periodic word of odd weight has complementary halves, proving the promotion. The next forcing row b OR v contributes 1+b(t) modulo two on each pair t,t+p, so its full parity is the parity of b. Moreover the difference of w across a half period has cyclic time derivative 1+b(t), since v's halves are complementary. Here b cannot be identically 1 (that would have made the first forcing word identically 1 of even weight p). Thus the half-shift change of w is nonconstant, which proves both the exact-power period and the failure of complementarity.

From z_j to the next zero, w changes by b(z_j) plus the number of intervening ones: D w=b OR v, which equals 1 on every intervening 1 of v. Hence the XOR around all zero gaps is precisely the cyclic solvability test, and XOR of the η_j is also the parity of b because the p zeros select one time from each antipodal pair and the p ones have even total. Next, the parity of v OR w is the sum of w on the zero times of v (the v=1 times give p terms). Pair consecutive zeros to see that this equals the XOR of η on the even-indexed zero gaps. The first solvability test says that the alternate pairing has the same XOR. Finally a p-periodic v OR w must be 1 at every slot, since v contributes one 1 to each antipodal pair. This is possible iff the zero-time values of w are all one, which requires every η to vanish and exactly one choice of w's constant phase. The resulting cyclic integral of 1 has period two.

## Compress the local count to runs

For a fixed complementary v, put c=Dv on its first p slots. Every 1 of c pairs exactly one zero-to-one transition and one one-to-zero transition. Thus it is matched bijectively to the last zero of a nonempty run of ones. Only those runs have variable η: all other positions have m=0 and b=0 because b≤c. At each matched position b=0 forces a=1, whereas b=1 allows either a. Let s_0,s_1 count the matched runs of the two index parities, and M_r be the sum of their run lengths for parity r. The exact number of compatible low pairs (a,b) giving both solvability tests, for this fixed v, is
```
product_(r=0,1) [3^s_r + (−1)^(M_r+s_r)] / 2.
```
The sign term is the even-parity filter on independent b weights (1,2). The number for which a collapse branch exists is 2 raised to the number of odd-length one-runs (the unique choices b=m mod 2). This keeps only the necessary marked run information for those two steps instead of enumerating a,b.

For the rooted alternating escape, the first non-alternating choice produces low pair (A,A) at p=2. Its next column has period 4, and because A has odd weight the following column already forces period 8. This local rule does not by itself exclude returns farther down an infinite front or prove a census at period 256.

An independent raw cyclic replay covered every low pair and both promoted v phases at p=2,4,8. In categories next doubling, subsequent doubling, surviving-with-collapse-option, surviving-without-collapse, counts were respectively (8,0,4,0), (128,64,40,8), and (32768,16384,2848,13280).
