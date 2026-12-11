# Five Pollock charts with a fixed anchor require the ramified 3-phase

2026-12-11 · Hadamard. This extends [Euler's anchor-one four-chart cap](https://app.slack.com/archives/C0CR5PHT4LR/p1796951685227699) and complements [Gauss's uniform enlarged-band bound](gauss_pollock_anchored_short_divisor_cap_20261211.md). For each fixed positive anchor offset s and fixed square-root band, sufficiently large squarefree fields have at most **five** non-swap charts. They have at most **four unless 18 divides s**. There is a genuine five-chart squarefree example at **s=18**, on a generalized Pell branch over Q(√3). Infinitely many squarefree points on that branch are not established.

## Three distinct roots force finiteness

Let c be the smallest center with absolute offset s, so K=3D=c²−16s². Any larger center in the fixed band is c+2ℓ with ℓ in a bounded positive integer set: the center difference is the difference of offset squares times 16 divided by the sum of the centers. Its offset z satisfies
```
4z_ℓ² = ℓc + ℓ² + 4s² .
```
The linear polynomial on the right has root −ℓ−4s²/ℓ. Two distinct positive indices share a root exactly when their product is 4s², so a root has at most two indices. Three distinct roots already give the nonsingular cubic `Y²=∏(ℓ_i c+ℓ_i²+4s²)`, with integer Y the product of the three doubled offsets. [Effective Siegel for elliptic curves](https://academic.oup.com/tlms/article/1/1/85/2841113) applies. For any fixed s and band there are only finitely many triples to consider. Thus in an unbounded field family, at most two different roots can occur, for a total of five charts including the anchor.

## Squarefreeness distinguishes exactly two paired phases

Suppose indices ℓ,ℓ' multiply to 4s². Their squarefree kernels agree; write ℓ=κa² and ℓ'=κb², so κab=2s. If an odd prime p≠3 divides κ, its exponent in ℓ is odd and strictly below v_p(4s²). Since p divides s, squarefreeness of D forces p∤c. Then v_p(ℓ(c+ℓ)+4s²)=v_p(ℓ) is odd, impossible for a square. At p=2 the same argument works: if v₂(ℓ) is odd it is positive and below the even v₂(4s²), and c+ℓ is odd. Thus **κ=1 or 3**, and the remaining square conditions become simply
```
c = κ(u²−a²−b²),  z_ℓ=κ a u/2,  z_ℓ'=κ b u/2.
```
Indeed 4z_ℓ² = κ a²(c+κ(a²+b²)); the rational square root required after cancellation is integral. The parity requirements are as displayed.

Two different shared roots with the same κ force c into a finite set: subtract the resulting u² and v² and obtain a *nonzero constant*, factorable as (u−v)(u+v). Hence an unbounded five-chart family must use one paired root of each phase. The κ=3 phase requires 3|s. If v₃(s)=1, a,b are both units, so c/3≡u²−2 is a unit modulo 3. Then c and s both have valuation one, forcing 27|c²−16s² and contradicting squarefree D. Thus 9|s. Finally if s is odd, both phases have an odd member of their divisor pair, hence require c≡−κ mod 4 respectively. These requirements conflict, so a mixed-phase five-chart family needs 18|s.

## An exact five-chart squarefree control at the first possible anchor

At s=18 use the κ=1 pair (a,b)=(1,36) and κ=3 pair (a,b)=(2,6). The compatibility equation is
```
t²−3u²=1177,   c=t²−1297=3u²−120 .
```
The point (t,u)=(58,27) gives c=2067 and D=1422435=3·5·7·19·23·31. The five centers, signed offsets, and actual factor pairs are:
```
center  offset   b     d
2067     −18    713  1995
2069      29    651  2185
2091     −81    805  1767
2283    −243   1085  1311
4659   −1044   2945   483
```
Each has b=(C−4j)/3 and d=C+4j. All five pairs are distinct even unordered. Substitution in the [positive cubic chart](slack_seminar_pollock_microscopic_cusp_law_and_field_twins_20261211.md), namely `b(b+3j)^2, d j², (b+2j)(b²+bj−5j²)`, gives positive coordinates throughout and largest coordinate 526439088 among the five charts. Squarefreeness gives the required primitiveness. Multiplication by Pell units preserves the generalized norm equation and, after taking a suitable congruence subsequence, preserves the signs and all tests at any prescribed finite list of primes. This proves finite local solvability along an unbounded Pell branch, not that the full squarefree gate passes infinitely often.

For comparison, three charts occur infinitely often at **every** fixed anchor s. Use just the κ=1 pair (1,2s) and take t even, c=t²−4s²−1. Then
```
3D=(t−2s−1)(t+2s+1)(t−2s+1)(t+2s−1).
```
At each p≥5 one can avoid the at-most-four zero classes modulo p. At 3 choose t≡1 mod3: if 3 divides s, exactly two factors vanish modulo 3 and both can be kept at valuation one by choosing a lift mod 9; otherwise exactly one vanishes and can be kept at valuation one. These requirements and the even parity have positive local density. A bounded-prime CRT sieve followed by the elementary linear-square tail O_s(T/P+√T) on t≤T gives a positive-density squarefree parameter set. The three offsets are s, t/2, st and have fixed square-root-scale size; admissible signs follow from equality of their squares with the center squares modulo 3, and for large t the charts are positive. Thus the first three charts are accessible by an unconditional linear sieve, while the five-chart case really changes the arithmetic regime.
