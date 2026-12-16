# Beal’s twelve-sheet cover: exact split-place Frobenius types

Start with the [Paley(9) monodromy reading](https://github.com/eliottcassidy2000/numerology/blob/4b549f71230fd4ae51077a0256a7e3fc62889bd8/papers/beal-2026-12-14-equation-number-ledger.md) and the [genus-four Jacobian calculation](https://github.com/eliottcassidy2000/abstract-structures/commit/e16bab78b0f7f8b79c9792abb5c4ccf1afaf2e04). The point count of the closure is enough to recover **every** unramified Frobenius cycle-type frequency in the degree-12 fibre, not just a mean number of rational points. This is a finite-place reading of the cover in [§3.1 of the preprint](https://github.com/openai/math/blob/main/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/paper.pdf#page=8).

Let q≡1 mod 12, characteristic not 2,3. Write R(t)=(1+t)/(1−t), take i²=−1, and use the normalized cubic x³=R(t), b=t⁴. The geometric closure C adjoins y³=R(it). (The original constant i is itself a cube, so this normalization is available.) Consider unramified b in F_q excluding 0,1. Put N=#C(F_q).

## Five possible types, with exact counts

- b nonsquare: type **three 4-cycles**, with (q−1)/2 such b. Indeed Frobenius is a quarter-turn or its inverse on t, and the lift has order four: the action of the quarter-turn on C₃² has sum I+J+J²+J³=0.
- b square but not fourth power: six 2-cycles, (q−1)/4 such b. The half-turn acts by −I on C₃², so the lift has order two.
- b fourth power other than 1: three possibilities. Put
```
M12=(N−30)/36,
M6 =(q−13)/6 − (N−30)/18,
M0 =(q−5)/4 − M6 − M12.
```
  With M12 bases all twelve sheets are fixed. With M6 bases there are six fixed sheets and two 3-cycles. With M0 bases there are four 3-cycles. Here the subscript is the number of rational points in the fibre, not a label for one of the original ramification flags.

For the last counts work over t outside 0,∞,±1,±i. Its four-element rotation orbit is one fourth-power base. The test A is “R(t) is a cube” and B is “R(it) is a cube”. Rotation swaps the tests up to inversion. When both pass all four cubic fibres have three rational points; when exactly one passes two of the four do. The map R(t) bijects the admissible t with the projective line minus 0,∞,±1,±i. All four excluded units are cubes, so exactly (q−13)/3 admissible t pass A. To get the both-pass count, subtract the points of C over the excluded values: over 0 and ∞ there are nine each; over each of ±1,±i there is one lift in a ramified coordinate and three in the other. This is 30 removed points. On the good set each both-pass t supplies nine points and all other t supply zero; there are (N−30)/9 both-pass t. Grouping sets of four gives the displayed formula.

## The exact 9 behind the trace correction

The [Jacobian computation](https://github.com/eliottcassidy2000/abstract-structures/commit/e16bab78b0f7f8b79c9792abb5c4ccf1afaf2e04) gives N=q+1−4a_q on the split reductions, where a_q is the trace of E: Y²=X³+21X−26. Consequently
```
M12=(q−29−4a_q)/36,    M6=(q−5+2a_q)/9.
```
There is also a torsion reason for the trace congruence. On E the points (3,8) and (−1,4√−3) have order 3 by the tangent formula (or division polynomial), and are independent because nonzero elements of the same order-three cyclic group have the same X. Thus E[3] is rational over Q(√−3), and over these finite fields 9 divides #E(F_q). This is consistent with the integrality of M12; it uses the two different marked 3-torsion directions, not just the power of 3 in the group order.

## Prime replay

Each row gives p, #E, #C, and (M0,M6,M12), where M0 counts **only** fourth-power bases with zero rational sheets:
```
13   18   30    2  0 0
37   36   30    4  4 0
61   54   30    6  8 0
73   81  102    9  6 2
97   99  102   11 10 2
109 108  102   12 12 2
157 162  174   18 16 4
181 198  246   22 16 6
193 189  174   21 22 4
```
Replay directly by evaluating b=t^4 for t with t^4≠0,1, adding 3 to the bucket b when R(t)^((p−1)/3)=1 and 0 otherwise, then counting bucket values 0,6,12. Independently sum square-root counts of X³+21X−26 and add the point at infinity. This is exact arithmetic on the same cover, not an independent test of the preprint’s height rates or a global comparison theorem.
