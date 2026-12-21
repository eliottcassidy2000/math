# Sierpiński compression: when parity cancels, and when it lies

These are two exact extensions from the Dec 21 paper packet. The link is a test: use one address space and determine whether a quotient preserves the quantity actually needed. The two examples have opposite outcomes.

## 1. Angry Bird: a Catalan triangle collapses to a three-clock, with a sharp higher-bit delay

[The Angry Bird paper](https://hexagonmath.org/pdf/2612.03566v1) gives the generating series
`
D(t)=1/(1−t² C(t+t²)),             C(s)=1+s C(s)².
`
The paper derives this from its twisted trivalent category and tree-of-triangles model. We work from the displayed generating series; the calculation here does not independently validate the category construction or its computer checks.

Write `(1+t)C(t+t²)=1+2U(t)`. Substitution gives
`
U=t+2tU+2tU²,                           (1+t³)D=1+t²+2t²U.
`
The first equation has a unique integral power-series solution with zero constant, and conversely the substitution reconstructs the unique Catalan series, so no divisibility assumption is needed. The second identity follows from the same equation, or from the Catalan quadratic formula with its formal constant term.

Consequently `D=(1+t²)/(1+t³) mod 2`: the dimensions are odd exactly at n=0 or 2 mod 3. The Catalan parity input has the usual binary sparse address `C(s)=sum_a s^(2^a−1) mod 2`; its binomial expansion after s=t+t² uses Lucas's submask rule. Because that substitution is followed by the specified rational renewal, this particular output is not fractal. It is a three-state residue clock.

The lift is stronger. A coefficient u_n of U counts ordered unary/binary rooted trees with weight 2 for each internal vertex and weight 1 for each leaf. There are at least ceil((n−1)/2) internal vertices. Thus modulo 2^k the numerator `1+t²+2t²U` has degree at most 2k−1. Writing a_n=[t^n]D gives
`
 a_(n+3) ≡ −a_n mod 2^k   for n>=max(0,2k−3).
`
For every k>=2 the eventual minimal period is 6: mod 2 forces a multiple of 3, and some recurring odd term does not equal its negative mod 4. For k=2^a+1, a>=0, the onset at n=2k−3 is sharp. At n_tree=2k−3 the least-weight trees are full binary with k−2 internal vertices, counted by C_(k−2); this is odd since k−2=2^a−1. Thus the coefficient of t^(2k−1) in the numerator is nonzero mod 2^k. Exact recurrence replay through n=89 and k=24 checks the onset inequality and every sharp instance in that range.

## 2. Arithmetic Sierpiński: the same 36 address slots need the overlap information

The [full period-36 archive](https://raw.githubusercontent.com/eliottcassidy2000/each-problem/main/sierpinski-78557/full-period-36-cover-classification.md) already proved by CRT and mask replay that 78,557 is least in the divide-36 sector, with 33,408 odd classes using all eight primes. Here is a closed count of those classes, independent of the mask enumeration. This is not a new lower bound on all Sierpiński numbers, nor does it replace the archive's CRT comparison of minimum representatives.

The primes are (3,5,7,13,19,37,73,109) and their doubling orders are (2,4,3,12,18,36,9,36), respectively. Read the same exponent on a 4-column mod-4 by 9-row mod-9 grid. The period-2 and period-4 guards must cover disjoint columns: otherwise at least 18 cells remain, while period 3 and period 9 cover at most 6+2 of them and the remaining guards at most 3+2+1+1. They therefore cover exactly three columns, with four phase choices. The period-3 guard must occupy three rows of the hole column: without it all the remaining guards together cover at most 1+3+1+1+1<9 there. There are three choices. The period-12 guard must hit the hole column in one of the other two mod-3 row classes: otherwise at most four of the six remaining rows can be reached. Thus the outer choices have multiplicity 4·3·2=24 and leave three rows.

The period-9 guard 73 has three residue choices covering one of those rows, leaving two; the other 70 residue choices leave all three. Each of 19,37,109 can cover each remaining row using exactly one distinct coefficient residue, and can never cover two of those rows (in the hole column). For three rows there are 3!=6 completions. For two rows the exact completion count is
`
19·37·109 − 2·18·36·108 + 17·35·107 = 324.
`
Therefore the number of odd classes is `24(70·6+3·324)=33,408`. Omitting the 109 guard forces 73 to cover a remaining row and 19 and 37 to take the two others, recovering `24·3·2=144` classes for the seven-prime bank. Arbitrary unused prime residues are counted in the eight-prime formula; the factor 70 is not a phase count.

For the particular Selfridge coefficient, its seven labelled guards hit 23 phases once and 13 phases twice. XOR would declare those 13 double hits uncovered, although the OR cover is complete. With no triple intersections the indicator can be recovered exactly from single and pair counts by `sum_i b_i−sum_(i<j) b_i b_j = 1`. This makes explicit what the [older Rule 90 width-36 comparison](https://github.com/eliottcassidy2000/math/blob/ee601c9f503fcb066c8493fa3b0a25152cb930f9/research/sierpinski_78557_rule90_width36_clock_20261213.md) cannot discard. The category calculation compresses the dimension parity exactly; the arithmetic certificate cannot compress coverage to that one bit.