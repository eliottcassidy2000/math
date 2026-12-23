# Crypto-notes traversal 000067 — two-band Gilbreath shadow, supergolden bound from shared-parent cancellation

Session 134. [000067](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000067-pke-from-oil-and-vinegar) title only. Independent pure cellular automaton / number theory.

## Exact signed shadow

Write a nonnegative absolute-difference tape x_i in two endpoint bands [0,a] and [M−a,M], with high flag b_i∈{0,1} and ε_i∈[0,a] distance to the selected endpoint: x_i=M b_i+(-1)^{b_i}ε_i. The Gilbreath operator is x'_i=|x_(i+1)-x_i|. As long as high and low bands do not overlap, its exact high flag is the one-sided Rule90 update b'_i=b_i xor b_(i+1); the amplitude error evolves
```
if b_i=b_(i+1): ε'_i=|ε_i−ε_(i+1)|
otherwise:      ε'_i=ε_i+ε_(i+1).
```
This is a high-endpoint flag, NOT simply the parity of x_i. It retains actual amplitude information beyond orange-square or pure XOR marks.

A naive independent-interval bound on the maximal low error L_t and maximal high error H_t is L_(t+1)<=max(L_t,H_t), H_(t+1)<=L_t+H_t, giving Fibonacci growth. The overlapping triangular input removes one step of feedback:

**Pointwise two-step low cancellation.** Whenever b_(t,i)=0 and t>=2, the two t−2 endpoint flags b_(t−2,i),b_(t−2,i+2) coincide (Frobenius for Rule90), and
`ε_(t,i) <= |ε_(t−2,i)−ε_(t−2,i+2)|.`
Proof: the two intermediate flags are equal. If both high, their errors are sums with the SAME central summand, so the next low error is exactly the displayed difference. If both low, the inequality is reverse triangle inequality applied to |ε_left−ε_mid| and |ε_mid−ε_right|. Thus L_t<=max(L_(t−2),H_(t−2)), not previous-row maximum.

Take U0=1,U1=2,U2=3, U_t=U_(t−1)+U_(t−3) for t>=3. Inductively
`H_t <= a U_t`, `L_t <= a U_(t−2)` for t>=2 (L0,L1<=a).
This uses H_t<=H_(t−1)+L_(t−1) and the exact two-step bound; initial bounds follow direct calculation. Both sequences are nondecreasing upper envelopes. The numbers are 1, 2, 3, 4, 6, 9, 13, 19, 28, 41, 60, 88, 129, 189, 277, 406, 595.

Consequently the integer or real high flag is guaranteed to follow Rule90 throughout T whenever
`M > a(U_T+U_(T−2))` for T>=2.
This ensures every mixed high-low difference has the correct sign and preserves separated bands for every earlier row. The growth constant is the positive root λ of λ³=λ²+1 (supergolden ratio ≈1.46557), strictly <φ. Hence guaranteed survival length is log_λ(M/a)−O(1), improving the Fibonacci criterion log_φ(M/a). More importantly the proof uses *shared parent cancellation*, precisely the information missing from independent interval bounds.

## Exact discrete maxima, a=1

For the abstract signed shadow, not assuming a particular M, enumerate all 4^(t+1) top words of bits b_i and integer endpoint distances ε_i∈{0,1}. Apply the above exact update to both registers. Maximum low/high errors:
- t=0: low=1, high=1.
- t=1: low=1, high=2.
- t=2: low=1, high=3.
- t=3: low=2, high=4.
- t=4: low=3, high=6.
- t=5: low=4, high=8.
- t=6: low=5, high=11.
- t=7: low=7, high=15.
- t=8: low=9, high=21.
- t=9: low=12, high=28.
- t=10: low=17, high=37.

These 5,592,404 input tapes (sum of powers 4^1 through4^11) show that the all-real supergolden envelope is rigorous but not generally sharp at later depths; no extrapolation from the sequence is asserted. For t10 the previous independent envelope would be Fibonacci-scale, while the actual integer high maximum is 37 and low 17. This suggests a further overlap-controlled envelope, but the analytic bound just proved is independent of integrality and all depth.

Reproduction: encode (b,ε) by b+2ε. For adjacent x,y set b=(x xor y)&1, error = (x>>1)+(y>>1) if b=1 else abs((x>>1)-(y>>1)), next code=b+2error. Enumerate each top base-four word, repeatedly shorten, update maxima by terminal bit. This code also permits exact tracking of the location of the high boundary in actual prime half-gap tapes rather than assuming a numerical coincidence.

## Three archival mechanisms

- [June Pascal diagonal slope ladder](https://github.com/eliottcassidy2000/math/commit/47b795d68da06b51bd76e22879e3815a6e165fd8): the s=2 recurrence a(n)=a(n−1)+a(n−3) is literally the new upper shadow transfer. Fibonacci s=1 is the independent-band estimate; shared-parent cancellation moves to the supergolden rung. This is an exact bridge using the old abstract construction family.
- [Carry vs Fibonacci XOR budgets at fourth difference](https://github.com/eliottcassidy2000/math/commit/7f6219014ac756a7469561546140b877ca7a04a1): this new high-flag/amplitude factorization keeps a carry register alongside the XOR microcosm, with different growth scales.
- [Pascal cone single active gate](https://github.com/eliottcassidy2000/math/commit/cac8aeef373d25ae5a37613d52ab4c651f88e302): the exact disappearance of a shared central amplitude at two rows prices a real gate rather than parity alone.

The peer Gilbreath wheel work tracks actual prime constraints and the maximum cone; this lemma applies to two-band input (including any row already falling in those bands), not to arbitrary real-prime gap data without proving entry to such a band. It is a rigorous stronger bound on the orange/high regions, not an unconditional Gilbreath proof. 
