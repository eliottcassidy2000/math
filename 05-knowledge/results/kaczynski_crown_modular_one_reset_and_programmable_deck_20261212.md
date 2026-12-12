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

## The complete one-B precision tradeoff modulo p^e

In the weight-one slice let L=k−1 and v=floor(log_p L). Put t=max(0,v−e+1) for e≥1. The exact minimum of the *longer* of the two jets, with the other jet arbitrary, is
```text
p=2 : 2^(t+1)−1,
p=3 : 1 if e≥v+2, and 3^t+1 otherwise,
p≥5 : p^t.
```
This is complementary to Shannon's [one-A precision result](https://app.slack.com/archives/C0CR5PHT4LR/p1797065403354709). One B produces a geometric polynomial in the A multiplier instead of a binomial power of the B multiplier.

For a pair whose displacement is d=p^w u, with p not dividing u, the factor S_u(T_A^(p^w)) has unit constant term. The common prefix powers of T_A are units as well. Consequently both ends see the same first nonzero order modulo p^e, determined by D S_(p^w)(T_A). Higher w is always at least as difficult, since each further geometric factor multiplies the old polynomial. It is enough to take w=v.

At odd primes x'=T_A−1 is an invertible integral change of formal variable (its linear coefficient is −2). In this coordinate S_(p^v) has coefficient binom(p^v,j+1) at x'^j, of valuation v−v_p(j+1); the identity follows from binom(p^v,j+1)=p^v/(j+1)·binom(p^v−1,j), the last binomial a unit. Its first coefficient below valuation e is thus at order p^t−1. For p≥5 the other factor D is a unit. At 3 the constant term of D is exactly 3 and its linear term is a unit. For e≥v+2 the constant survives immediately. Otherwise all coefficients before order 3^t are divisible by 3^e: the first potential geometric contribution at 3^t−1 is still multiplied by the constant 3. At order 3^t that contribution times the linear unit is the only one of valuation v−t (the constant times the geometric coefficient at order 3^t has larger valuation, or that coefficient is zero). This proves the odd-prime orders.

At 2 factor S_(2^v)(T_A)=product_{j=0}^{v−1}(1+T_A^(2^j)). The jth factor has constant 2 and first odd coefficient of order 2^(j+1), by Frobenius and the order-two reduction of T_A−1. Split that factor as twice a unit plus z^(2^(j+1)) times a unit, putting all terms below that degree in the first summand. To survive mod 2^e a term must choose the second summand at least t times. The least possible degree is uniquely obtained by choosing the t smallest weights, with sum 2(2^t−1). Its coefficient has valuation v−t, with no contribution of the same valuation from another subset at that degree. The swap factor D is a unit. Adding one to the first nonzero order yields the stated jet lengths.

## Optimal ordinary coefficient queries for either singleton slice

[Shannon's all-word read at infinity](https://app.slack.com/archives/C0CR5PHT4LR/p1797065472577429) uses at most k coefficient queries over every field. A singleton slice has an exact information-theoretic improvement. Suppose a word consists of L identical majority letters and one minority letter, with minority position indexed by j=0,...,L. Over F_p exactly ceil(log_p(L+1)) ordinary coefficient queries suffice and are necessary, even against an adaptive strategy. No reverse polynomial is needed.

Write T for the majority multiplier, either T_A or T_B. Repeated adjacent swaps from a fixed end-position reference give the difference
```text
P_j(x)−P_0(x) = ± D(x) (T(x)^j−1)/(T(x)−1).
```
In the ordinary coordinate x, T−1 has order r=1 unless p=5, when r=3. The polynomial D=−5x−10x²−7x³+x⁴ has the same order, so H=±D/(T−1) is a unit in F_p[[x]]. Let T=1+c x^r+..., c nonzero. At query i read coefficient of x^(r p^i). If j_<i is the previously recovered residue of j modulo p^i, Frobenius gives
```text
T^j = T^(j_<i) [1+j_i c x^(r p^i)+terms of higher order],
```
where j_i is the next digit and any higher digit is invisible at this query. Subtract the known coefficient from the reference and j_<i terms; divide by H(0)c to get j_i. Query at i=0,...,ceil(log_p(L+1))−1 and recover the integer j. Each coefficient has only p possible answers, so fewer queries yield too few transcripts. This sparse fixed grid is at x=0, not the Taylor jet at −1; it uses ordinary crown coefficients and succeeds when the two −1 jets require many read coefficients or larger p-adic precision.
