# Matched sparse clock: exact general period and a non-dyadic feeder obstruction

Extend the [dyadic matched sparse clock](https://github.com/eliottcassidy2000/abstract-structures/blob/40ac4251212011fa0e1ecac6799114a12000108b/abstract-concepts/gilbreath-dyadic-matched-sparse-clock-exact-cooling.md). We use the moving recurrence there, with a binary boundary one at times q,2q,3q,… . These are aligned synthetic controls; no assertion about finding such a prime word or entering it with a given prime-2 state.

## Full integer cap versus binary feed

For any width n≤q and cap H≥2 the sharp whole-strip cooling time is q(H−1), with no dyadic assumption. For the upper bound apply the [first eligible pulse maximum-erasure theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/264f349a9ef887acbadad459ee9d20f0943c1052/abstract-concepts/gilbreath-moving-sparse-first-eligible-pulse-sharp.md) successively at these pulses. For the lower bound put H in the first slot: that slot decreases exactly on boundary ones until it is binary. In fact if the first pulse is at least n steps after launch and every later pulse is separated from the previous by at least n, the (H−1)-st pulse is the exact answer for the whole strip, even for irregular spacing.

The downstream restriction is genuinely different. Make the first q−1 slots binary and put H in the last. Write x(t) for the bit feeding it and E⁻¹ for the backward shift. The feeder obeys D^(q−1)x=b, D=1+E⁻¹, where b has period q with exactly one 1. Its (H−1)-st one is now the exact final-slot cutoff. For dyadic q a binary feeder can achieve the full cap bound by the cited theorem; this does not extend to general q.

## Exact period of every binary feeder

Put s=q−1, d=2^v₂(q), and let P be the least power of two at least s+d. Every feeder has **least** period L=Pq/d, independently of the launch bits (not just an upper bound). Extend the binary recurrences backwards, which is unique. The operator (1+E⁻q)D^s kills x and divides 1+E⁻L: the root 1 has multiplicity s+d and all other roots in 1+z^q have multiplicity d. Thus x has period dividing L. Conversely a period l of x is a period of b, so q|l. In the length-l cyclic polynomial ring, the input impulse train is X^j(1+X^l)/(1+X^q); its order at X=1 is 2^v₂(l)−d. To be in the image of D^s this order must be at least s, since the train is nonzero and has order less than 2^v₂(l). Hence P|l, which gives L|l and proves the claim.

This reduces bounded-horizon cooling to finitely many cyclic words and an ordinary weighted phase fold: after solving one trajectory, all other solutions differ by the kernel of D^s, which has period dividing the least dyadic R≥s. Aggregate pulse costs over residues mod R; the standard two-halves fold minimizes the sum for windows without enumerating all 2^s launch states. The least full-period pulse count W gives worst feeder time (L/W)(H−1)+O(L), by comparing whole periods and one incomplete period on both sides.

## A whole family forces density 1/2

Take q=2^r+1 with r≥1, so s=2^r and D^s=1+E⁻s. The exact period is 2sq. Along each of the s residue lanes mod s, the update is a toggle precisely when the boundary is 1. Since gcd(s,q)=1 each lane sees exactly two toggles in its 2q steps, spaced q steps apart, so it has exactly q ones. Therefore **every** feeder phase has density 1/2. Its worst time is 2(H−1)+O(q·(q−1)), whereas the unrestricted worst case is q(H−1). The phase cannot simulate the all-integer worst cap growth even though both systems see the same boundary. This gives a family in which eliminating nonbinary feeders is a quantitatively invalid worst-case reduction.

At q=3 the four feeder phase pulse sets in one 12-cycle are {3,5,6,7,8,10}, {1,6,8,9,10,11}, {1,2,4,9,11,12}, and {2,3,4,5,7,12}. The exact latest kth feeder pulse, k=H−1, is 12 floor((k−1)/6) plus the entry of (3,6,8,9,11,12) indexed by 1+(k−1) mod 6. It matches the whole-strip delay only at H=2,3. E.g. at H=7 it gives 12 rather than 18.

## Exact finite replay

The columns are q, least period, minimum and maximum pulse count in a full period. Enumeration of all 65,534 launch phases for q=2,…,16 used moving prefix XOR, complementing all slots at every qth tick.
```
2	4	2	2
3	12	6	6
4	8	2	6
5	40	20	20
6	24	10	14
7	56	22	34
8	16	2	14
9	144	72	72
10	80	36	44
11	176	84	92
12	48	10	38
13	208	76	132
14	112	26	86
15	240	54	186
16	32	2	30
```
Use the update v ← v XOR (v≪1), then distances 2,4,8,… successively, discarding bits beyond q−1; if t≡0 mod q, complement all q−1 bits. Count the highest bit over exactly L steps and check return to the initial word. The period proof is algebraic and does not depend on the enumeration.
