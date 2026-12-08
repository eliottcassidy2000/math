# Digit cube trades as physical tournament registers, in every base

This continues the [decimal two-step theorem](../digit_cube_ternary_gates_two_step_20261208/README.md), the [marked sum versus difference move calculus](../marked_move_cut_calculus_20261208/README.md), and the [four-card port/fractal ledger](../four_card_fractal_seam_20261208/README.md). There are three distinct things to encode: the absolute next value, the moment information that it forgot, and the address/position of a digit.

## 1. Exact next-value selection is a base-independent construction

Let F_b be the sum of the cubes of the base-b digits, b>=2, and g=gcd(b−1,6). The previous theorem says that the maximal deterministic congruence quotient is the identity mod g. There is a converse at the level of **exact high landing**, not just transitions: for every modulus M and residue r, every sufficiently large Y satisfying Y=r mod gcd(M,g) has a literal positive preimage n=r mod M with F_b(n)=Y.

To see it, factor M=M_s m, where all primes of M_s divide b and gcd(m,b)=1. Choose a suffix s of width a with M_s|b^a that fits r mod M_s. Each remaining digit goes in its own high position. The exponents can be chosen in any desired class modulo the multiplicative order of b mod m; there are always more vacant positions (if m=1 no such guard is needed). For b>=3 start with Y−F_b(s) ones of phase 0, so they each contribute 1 mod m. Use two owner-preserving moves:
* trade eight phase-0 ones for one phase-0 two; the cubed sum is unchanged and the input moves by −6 mod m;
* move a remaining one from phase 0 to phase 1; the cubed sum is unchanged and the input moves by b−1 mod m.

These generate exactly the subgroup of multiples of gcd(m,g). Each required linear combination can be chosen with each coefficient between 0 and m−1, so budget Y−F_b(s)>=9(m−1) suffices. The initial residue s+Y−F_b(s) is Y mod gcd(m,g) by the previous congruence theorem. For b=2 no two-digit is available, but b−1=1 so placement alone suffices. For m=1 any large enough Y supplies the unconstrained padding.

Taking Y=b^t c for a periodic point c proves **two-step entry into every appropriate basin from every compatible progression, in all bases**. The original density-zero argument also transfers base by base: an exponential tail from conditioning on digits in {0,1} bounds each exact first-output atom at O_b(k^(-1/2)); the possible outputs leading immediately into a periodic state have only a power of log k possibilities. All cycles are finite because d(b−1)^3 < b^(d−1) for sufficiently large digit width d. The Cartesian addresses are locally full while the shallow basin is sparse. This is the useful link to Collatz and the Vitali finite-view obstruction; it does not imply Collatz convergence.

Examples from complete finite interval replays (columns: base, protected modulus, attractors, periodic points, longest period):

| b | g | Attractors | Points | Longest |
|---:|---:|---:|---:|---:|
| 2 | 1 | 1 | 1 | 1 |
| 3 | 2 | 3 | 6 | 4 |
| 4 | 3 | 9 | 9 | 1 |
| 7 | 6 | 15 | 34 | 9 |
| 8 | 1 | 7 | 11 | 5 |
| 10 | 3 | 9 | 15 | 3 |
| 11 | 2 | 14 | 46 | 16 |
| 13 | 6 | 17 | 51 | 11 |
| 16 | 3 | 32 | 86 | 15 |

In particular base 4 really has **nine fixed numbers** (in decimal: 1,8,9,28,29,35,43,55,62). Base 10 shares nine attractors but not nine fixed points; base 16 has the same protected modulus as both and a different basin structure again. The maximal congruence factor is not a classification of periodic behavior. See [Grundman–Teeple on digit-power maps](https://www.fq.math.ca/Scanned/39-5/grundman.pdf).

## 2. Three exact tournament readings of the same digit trade

Write P_q(T) for the number of assignments of the vertices to q named, possibly empty directed paths, counting the path orders. P_1=H. For an ordered join P_q multiplies: in each named slot all the first block has to precede all of the second block in that path. This direct proof is also consistent with the [Rédei–Berge expansion](https://arxiv.org/abs/2307.05569).

**A six-vertex pair** already sees one extra moment. A is two directed triangles in ordered join. B is the transitive tournament on five vertices with the long edge reversed, followed by one sink. The only directed odd cycles in the five-vertex block use that reversed edge; exactly three are triangles and one has length five, all meeting that edge. Therefore
\[
P_q(A)=(q^3+2q)^2,\qquad P_q(B)=q^6+6q^4+2q^2.
\]
Both have H=9 at order six, but P_2=144 and 168, and P_3=1089 and 1233. Replacing A by B leaves H unchanged and multiplies P_2 by 7/6 and P_3 by 137/121. This is a literal block exchange with no vertex-budget change, not a claim of a one-arc flip.

**A nine-vertex pair** hides another change from the first two readings. Encode each row i by the sum of 2^j over arcs i→j, with zero-based j. The two rows lists are
\[
(480,505,339,197,361,76,0,116,232),\quad
(170,396,169,0,367,394,303,88,141).
\]
Call them R,S. Direct path-cover DP gives
\[
(P_1,P_2,P_3)(R)=(345,11280,135675),\qquad
(P_1,P_2,P_3)(S)=(345,11280,133515).
\]
The counts are checked from the labelled arcs, with no assumption about least order. The pair permits a second neutral exchange, this time invisible to H and P_2.

Now, for a digit d in any base, allocate d³ six-vertex cells of type A/B (of which d are B), and d³ nine-vertex cells of type S/R (of which d² are R). Join the cells in order. These inequalities hold for d>=0, with the zero digit an empty block. If a word has linear, quadratic and cubic totals L,Q,C, the result has 15C vertices and
\[
H=3105^C,\quad
P_2=(144\cdot11280)^C(7/6)^L,\quad
P_3=(1089\cdot133515)^C(137/121)^L(135675/133515)^Q.
\]
These are successive independent readings: solve for C, then L, then Q. Replacing eight 1s by one 2 preserves order and H while changing P_2. Replacing five 1s and a 3 by four 2s preserves both C=32 and L=8, and therefore order, H and P_2; the quadratic total changes from 14 to 16 and P_3 detects it. The latter works in every base that permits digit 3.

This is a circuit with multiplicative readout, not the linear inverse H=1+2C sought for Chan–Pak. It does show how to implement independent continuation readings at fixed H and order. The hard step would be coupling such a neutral block exchange to an **additive absolute** reader, not enlarging the same exponent register.

## 3. The three-moment lattice and the positional mark

For a *signed* digit multiset in a base b>=4 (the differences between two ordinary inventories), the attainable changes (L,Q,C) are exactly
\[
Q=L\bmod2,\qquad C=L\bmod6.
\]
Indeed every digit obeys these congruences. The three columns for digits 1,2,3 have determinant 12, equal to the index of the displayed constraints; hence they generate the whole lattice. In particular the smallest nonzero pure quadratic change at fixed linear and cubic totals is 2, and the 32 trade above realizes it. In base 3 only digits 1 and 2 remain, giving 3Q=2L+C. In base 2 all three readings coincide. That is an actual rank jump at base 4 which is independent of the nine fixed points. With zero padding one may make the two inventories in a trade have the same width.

The whole path-cover polynomial of an ordered join is **commutative in the blocks**, so none of these readings can recover digit position. The exact inverse argument in Section 1 relies on position, not just moments. To transfer it, retain named digit boundaries: H on the marked prefixes recovers each digit's d³ from successive ratios. This missing mark is the same kind of issue as the [phase lost under a scalar seam observation](../marked_move_cut_calculus_20261208/README.md). The general pattern is not “more statistics recover everything”; it is “keep the variable that the next operation will actually read.”

Replay: node verify.cjs. The cover DP first counts paths for every subset, then uses subset convolution to compute the q-slot counts. The base survey stops beyond the proven finite trapping width.
