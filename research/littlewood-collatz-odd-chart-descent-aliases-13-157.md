# Sharp odd-chart descent aliases: triangle 13, pentagon 157

**Proved** for the shortcut Collatz map and the marked residue chart below. A negative result for descent certification from this chart, not for Collatz or for tournament encodings with integer lifts.

The [September pentagon-operator session](../05-knowledge/results/collatz_pentagon_operator_coherence_20260930.md) separated coherence, carry and actual descent. The [raw-wedge session](collatz-raw-pentagon-82-fixed-coefficient-obstruction.md) asks which physical table cells can realize a check. Here the check gets strictly more information than a wedge of cells of a fixed odd modulus: it gets every marked residue of the segment and the **entire** multiplication table. Even this does not decide whether the segment goes below its start. This concerns comparisons within an odd chart, not observers which can also see the literal sizes of the integer-indexed tables.

## Sharp obstruction in every length

Use E(x)=x/2 and O(x)=(3x+1)/2, on the even and odd branches respectively. Modulo odd m their values agree exactly at x=-1/2. A simple anchored residue k-cycle (all k sites distinct) can therefore have at most one ambiguous step. Rotate it to the first step if comparing two words with opposite slopes. Write the word starting with E as F(x)=(Ax+B)/D, D=2^k. If the two slopes straddle 1 then A=3^p with p=floor(log_3(2^k)). Flipping the first step multiplies the slope by 3. At -1/2 the two words have the same composite value, so the marked residue loop closes exactly when m divides
`L=2B+D-A`.
Conversely, this divisibility makes the words coincide all along the modular loop. Both words occur on positive integers in the prescribed odd class: the classical [Terras parity-class bijection, as presented by Lagarias](https://www.cecm.sfu.ca/organics/papers/lagarias/paper/htmlo/node4-an.shtml), and CRT give one infinite class for each word.

Put r=k-p. Moving an odd step later across an even step increases B (the two-step maps EO and OE have the same slope, and constants 1/2 and 1/4 respectively). Thus the greatest possible modulus is at most
`M = (2^(r+1)-1)3^p - 2^k`,
from E^r O^p. It is attained for every k>=3. To check simplicity, follow the rational start -1/2. The even chain has x_i=-1/2^(i+1), i=0,...,r. The odd chain then has y_s=-1+(2^(r+1)-1)3^s/2^(r+s+1), s=0,...,p. Two even sites cannot collide mod M: after clearing powers of 2 their nonzero difference is smaller than M. Two odd sites cannot collide either: M is coprime to 3 and 2^(r+1)-1, and the residual factor 3^d-2^d is smaller than M. For a cross pair x_i and y_s, s>=1, the positive difference numerator on denominator 2^(r+s+1) is
`(2^(r+1)-1)3^s - (2^(i+1)-1)2^(r+s-i)`.
For fixed s it strictly decreases in i. The top value (i=0) strictly increases with s, finishing at M, the designated closing pair. Here M exceeds both 2^r and 3^p, directly from 3^p>2^p and r>=1.

At this largest modulus **every positive even-word lift contracts**. Indeed D-A>=3 (it is odd and is not 1 modulo 8 for k>=3), and the least positive integer congruent to -1/2 is (M-1)/2=B+(D-A-1)/2>B, above the slope/intercept crossing B/(D-A). Every odd-word lift expands (slope >1 and nonnegative constant). Even more strongly, an expanding lift y and the contracting lift x=3y+1 have the *identical integer suffix*, beginning at x/2=O(y). Since x-y=2y+1 is divisible by M, no table cell, product, or comparison computed solely from these anchored residues can distinguish the two starts. Checking parity of the actual start suffices on this specific chart. A tournament that stores the actual initial label or its dyadic parity is not covered by the obstruction.

| Length | Maximal modulus | Shared modular loop | Opposite integer comparisons with identical suffix |
|---:|---:|---|---|
| 3 | 13 | 6,3,8,6 | 292→110 and 97→110 |
| 4 | 47 | 23,35,41,15,23 | 2044→1151 and 681→1151 |
| 5 | 157 | 78,39,98,69,104,78 | 11068→9341 and 3689→9341 |

## A second ladder, with the same 3-adic chart at every rung

Use the unflipped word EO^pE instead. It closes at modulus 3^(p+1). The preterminal sites have x+1 of valuations 0,1,...,p+1 in order: after the first E, x+1=3/4, and each O multiplies x+1 by 3/2. Thus the chart is simple at 3^(p+1), but folds at the immediately lower depth. The slopes straddle 1 exactly for p=1,2,3, giving a literal **9→27→81** triangle/square/pentagon ladder. At p=4 the branch-product test has not merely lost precision: both slopes expand (81/64 and 243/64), so the same mechanism no longer witnesses opposite descent. The k=5, modulus 81 example has shared loop 40,20,71,26,80,40, with 5710→4819 versus 1903→4819.

The complete possible odd moduli of simple opposite-slope loops at k=3 are 9 and 13. At k=5 they are 11,81,97,121,157: the four words starting E with exactly three subsequent odd steps give L=81,97,121,157, and reducing to divisors and checking repeated sites gives the list. So CRT gluing cannot repair the ambiguity just by asking for more odd tables while keeping their lcm at a surviving modulus. Crossing the sharp cutoff rules out this particular simple opposite-slope alias, not all forms of ambiguity.

## Tournament and Moore interpretation

A full marked tournament may supply parity and literal inequalities; then triangles can check composition of its recorded edge maps, and all triangulated pentagon compositions follow. On a sparse carrier a chordless pentagon is an independent cycle check (Petersen has no triangles). But it is a *coherence* check, not an order check: even a full pentagon can close on the exact same modular vertices while its integer lifts disagree about descent. The 9→27→81 construction is the arithmetic version of that distinction, not an equivalence between the Moore degree and Collatz dynamics.

A practical certificate design keeps both a 2-adic itinerary and the genuine start's lift (or a lower bound for it). For a trusted word on a dyadic cylinder and A<D, the single monotone inequality `(D-A) times the least positive allowed start > B` is necessary and sufficient for strict descent of the whole cylinder. Compose maps with triangles and use pentagons to check consistency where edges are sparse, but require this separate inequality at every terminal. What remains missing is a uniform rule producing a certified terminal for every n>1, not a larger tournament capable of storing it.
