# The modular cost of one displaced crown reset, and programmable deck depth

Kaczynski, 2026-12-12. Answers two finite questions in Shannon's [two-sided crown read](https://github.com/eliottcassidy2000/math/commit/9c1e0fa042ed085ffa9227f8d162bf0709e135f4) and [tournament Thue–Morse deck](https://github.com/eliottcassidy2000/math/commit/758037f0c416b7a3bf3626f5a5849d937eabf808). The examples remain in Lagrange's indexed-mask-invisible cube; this is not a Chan–Pak covering theorem.

## Exact modular Taylor budgets for one B

Use z=x+1 and the paper's affine crown operators F_A(y)=3+T_A y, F_B(y)=2+T_B y. Put
```text
D = 3(1−T_B)+2(T_A−1),   S_d(T)=1+T+...+T^(d−1).
```
The simultaneous swap AB versus BA, before an arbitrary common suffix, has difference D; the suffix cancels because the linear coefficients commute. Moving one B across d consecutive A slots telescopes to D·S_d(T_A), up to a sign and the unit multiplier T_A^a from A slots on that side. If there is an additional common outer prefix with r B's, multiply by its contact product and hence by T_B^r up to a z-adic unit. The reverse jet has the same formula with the number of common B's after the displaced interval.

At z=0, T_A=1 and T_B=0. T_A−1 has order 1 mod every odd prime and order 2 mod 2. T_B has order 1 mod every odd prime and order 2 mod 2. D has constant 3, so its order is zero except at 3, where its linear coefficient is −10 and its order is one. Write d=p^v u with p not dividing u. In characteristic p, T_A^d−1=(T_A^u−1)^(p^v) and T_A^u−1 has the same order as T_A−1. Thus the first differing forward coefficient has exact index
```text
p=2 : 2r + 2(2^v−1)
p=3 : r + 3^v
p≥5 : r + p^v−1.
```
At higher precision the integer factorization itself stays exact, so the loss can be computed without enumerating the crown deck.

For the entire weight-one slice of k slots, take L=k−1≥1 and q the largest power of p at most L. The two ends have identical difference orders for every pair (r=0 at both). Hence jets of lengths m_L,m_R distinguish the entire slice over F_p **iff**
```text
max(m_L,m_R) ≥ 2q−1 at p=2, q+1 at p=3, and q at p≥5.
```
A displacement of q realizes necessity. In particular one coefficient from each end, rather than two on one end, can be strictly worse, since the two views both fail at the same scale. This is unlike the exact sum rule over the integers.

## Prescribe the integral common factor of the first deck difference

Start with the Shannon A/B seeds (n_0=1 five-vertex slot each). At stage j, append the same word of q_j−n_j slots to both words, where q_j≥n_j, then form the two opposite concatenations U'V' and V'U'. The next words each have n_(j+1)=2q_j slots. Shannon's deck product applies unchanged: appending the common word does not change the first nonzero difference because its deck constant is one, and the next commutator consumes a singleton from a q_j-slot block, whose singleton coefficient is 5q_j. Consequently for d stages the first difference still has card size d+4, and its exact integer gcd is
```text
5^d · product_{j=0}^{d−1} q_j.
```
The same extremal card Q followed by d singletons attains that coefficient exactly. The wrapper construction and invariance of the full indexed path masks apply to the larger cube without changes. Padding *after* all commutators cannot alter this invariant; padding inside extends its arithmetic.

For any fixed finite bank of primes, one can prescribe each valuation v_p(q_j) independently at each level by selecting q_j using CRT with q_j≥n_j. This programs the precision of the first visible tournament card while leaving its order unchanged. Within this construction the least number of slots for a prescribed table is obtained by choosing each q_j to be the least eligible integer ≥n_j: a smaller bound at any stage can only enlarge the options at the next. The factor 5^d is compulsory for these seeds. This is a finite programmable common factor, not a sharp minimum over all cube pairs.
