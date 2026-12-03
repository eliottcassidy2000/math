# Color-driven Fibonacci ropes, simplex carries, and tournament seams

## Color first, size second

The supplied prefix C,A,B,C,A,C,A,B,C,A,B,C,A,C,A,B,C is exactly
the prefix of the fixed point of C -> CA, A -> B, B -> CA, started
at C. This is a convention that selects a continuation, not proof
that the finite prefix forces a unique continuation under arbitrary
recursions. At the packet level CA -> (CA)B and B -> CA: the usual
two-tile Fibonacci substitution (see Dekking,
https://arxiv.org/abs/1909.13208).

Keep A, empty, B as the three exceptional rows before the ordinary
length-one C row (the middle row has no cells). Read ordinary rows
from their right edge. In the following, F_2=1, F_3=2, etc.
Define whole reusable words by V_2=C, V_3=CA, V_4=CAB, and
V_j=V_(j-1)V_(j-2) for j>=5. For j>=3, V_j is the (j-2)-nd
iterate of C; it has F_j cells. V_4 is a necessary separate
pointed seed: V_3 V_2 is CAC, not CAB. The last letter of V_j
is A for odd j>=3 and B for even j>=4; V_2 ends in C.

If the Zeckendorf blocks of a row are in order j_1>...>j_r, its
striped right-to-left word is exactly V_(j_1)|...|V_(j_r).
For j>=3, the prefix of length F_j+s, 0<=s<F_(j-1), consists
of V_j and the initial s cells of V_(j-1), since V_(j+1) is
their concatenation. For j=2 the only such s is zero. Iterate
on the shorter prefix. This makes each block literally the
same bookmarked piece wherever it occurs in the Ferrers triangle.
For example 12 is CABCACAB|CAB|C (8+3+1).

You can implement this without giving a natural-number address
to the generator: make the productions by color, cache each
block as a shared concatenation node, then append a C at the
small end of the current frontier. Merge two singleton unit
blocks into V_3; otherwise merge adjacent-rank blocks when they
appear at the small end. The newest block is always the smaller
one in the latter comparison. A structural next pointer per
block rank implements the comparison without an arithmetic test
on the row label. At the small boundary a carry repaints tiles:
the lengths agree but C|C becomes CA and, e.g., CA|C becomes
CAB. This is not a claim that a carry preserves the individual
colors. Larger unaffected blocks keep their identities. A lone
terminal letter does not identify rank or adjacency (V_3 and V_5
both end A). Keep the recursion ancestry, not just three labels.

Each update inserts one block and each carry removes one. The
exact number of carries in going from the empty row through
row N is N-s_Z(N), with s_Z the number of blocks of row N.
There are O(log N) shared whole-block templates and the current
frontier uses O(log N) references; the normalization takes fewer
than N merges for all N updates. Printing all cells still costs
quadratic output size. Row parity is a separate optional readout:
XOR the block lengths mod 2, with the Fibonacci three-phase
cycle; it is not the same as the A/B/C stripe label.

## The two axes and the umbral limit

Among rows 0<=N<F_k, allowable supports are independent sets
in the path of k-2 ranks F_2,...,F_(k-1). For r blocks, subtract
0,1,...,r-1 from their increasing positions to remove the mandatory
spaces. Thus their count is binomial(k-1-r,r)=S_r(k-2r), where
S_d(j)=binomial(j+d-1,d). This is a literal copy of the simplex
numbers in the Ferrers model, with simplex dimension equal to
the number of pieces. The block inventory is Q_k=Q_(k-1)+uQ_(k-2)
with Q_2=1 and Q_3=1+u. Forget the gaps and the inventory of m
slots is (1+u)^m instead. At u=1 the two growth laws are Fibonacci
(phi) and 2. The tournament tiling triangle is another simplex
slice: its unconstrained positions number binomial(n-1,2)=S_2(n-2).

Write b(d) for the smallest global budget for nonnegative d-simplex
summands. For each fixed d some finite budget exists (Waring–Kamke),
but there is no uniform constant, and the old mixed-radix argument
excludes a uniform O(d) bound. Indeed S_d(j+1)/S_d(j)=1+d/j.
When 1,...,k divide d, these k exact integral ratios implement
a carrying system up to the next coin S_d(k+1). The last target
below that coin has every digit maximal and needs d H_k terms:
a carry reduces the number of terms, so the normalized
representation minimizes it. Compare the exact polygonal budget
r on the r-gonal axis: Fermat–Cauchy gives the upper bound and
2r-1 needs r because below it the only positive terms are 1 and r.
See the formalization at
https://isa-afp.org/entries/Polygonal_Number_Theorem.html and
../pollock_simplex_axis_20261203/ for the prior budget work.

The Fibonacci substitution has fixed growth phi. A simplex row
has variable growth 1+d/j, greater than phi for j<phi*d and
less after. At (d,j)=(F_l,F_(l+1)) it oscillates around phi
with exact signed difference (-1)^(l+1)*phi^(-l-1)/F_(l+1).
This is a near match of growth, not an exact integer radix.
Adding slots with fixed dimension and increasing dimension
are different operations.

The staircase Young diagram exposes ordinary Pascal coefficients.
Unweighted Boolean choices give 2^m. In the small-step regime,
binomial(m,a)(t/m)^a tends to t^a/a!, hence (1+t/m)^m tends
to exp(t). For weak choices (simplex numbers), the corresponding
identity is sum_d S_d(m)(t/m)^d=(1-t/m)^(-m), with the same
limit for fixed t. Coefficientwise the rising factorials become
divided powers, S_d(m)/m^d -> 1/d!. This separates two limits
of the same staircase from the deletion-of-gaps mechanism.

## Extending a tournament from one end: an exact blue gate

Use path order and bits for forward/backward *free* chords. In
this convention reflection swaps positions without complementing
bits. Blue means the two complements of a tiling are both
reflection-fixed. Start with an n-vertex prefix (n>=3), append
k vertices, 1<=k<n, and write N=n+k. The last n-vertex suffix
of any symmetric extension is forced by reflection. The prefix
and suffix overlap in the old positions k+1,...,n. They agree
exactly when that overlap equals its own reflection. If the test
fails, no extension is blue. If it passes, all remaining free
chords join the two k-vertex end caps. Their k^2 positions make
k fixed ones and (k^2-k)/2 pairs under reflection. The exact
number of blue extensions is 2^(k(k+1)/2), out of
2^(kn+k(k-3)/2) unrestricted extensions. The same counts apply
to lifts of a labelled complement line (pin one representative).
In particular at k=1 the gate allows exactly two blue children
or none, irrespective of whether the parent line was blue. The
remaining black choices can all be counted without generating
them. This is one-sided growth, not symmetric growth at both
ends. Forgetting which tiling represented an isomorphism class
can lose this overlap test.

A second exact law: on an N-vertex board require both consecutive
windows of N-1 vertices to be symmetric, not necessarily the
whole board. In a stripe of chord gap g>=2 there are L=N-g bits.
The window reflections reverse the first and last L-1 bits.
Their product equates bits two steps apart. For odd L the
window reflections also identify the two phases, forcing a
constant. For even L the two phases are independent. At L=1
the single bit is free. There are therefore
2^(N-2+floor((N-2)/2)) such boards. Requiring whole-board
reflection as well equates the two phases for each even
L, leaving exactly 2^(N-2) boards, one bit per stripe. These
are labelled presentation counts, not Hamiltonian path counts
or quotient-metagraph incidence counts.

The transferable principle is to memoize the boundary that a
gluing can actually see. For Fibonacci rows it is the open
frontier in a color grammar; for an end extension of a tiling
it is the restricted overlap and its parity phases, not the
previous blue/black bit alone. Neither identifies Chan–Pak
gaps or determines the remaining Pollock budgets.

Run node check.js for the finite cross-checks.

## Strengthening: let the incoming cell choose the cut operation

If the next cell arrives precolored from W, C appends V_2, A
extends the final V_2 to V_3, and B extends the final V_3 to V_4.
Then erase cuts between consecutive ranks at the end. These
operations do not recolor any cell: the relevant equalities are
C+A=CA and CA+B=CAB as strings, followed by exact concatenations.
Indeed an old last rank >=4 permits a new rank 2; old rank 2
promotes to 3, old rank 3 promotes to 4, and any further carry
adds two to the rank, preserving the incoming letter's phase.
Count each promotion as one merge (between the old block and
the new cell) to recover N-s_Z(N). The earlier recoloring
description applies only to emitting an uncolored unit before
deciding its stripe.

## Golden growth inside every cyclic packet

On a circle with n=d+j positions, take the weight-d words and
mark one position. The new layer S_d(j+1) is all these words;
the old S_d(j) is the words with zero at the mark. Every
rotation orbit of size n/s has exactly j/s old words (a period
contains j/s zeros), so the ratio 1+d/j holds inside each orbit,
even for periodic words. With consecutive Fibonacci parameters
(d,j)=(F_k,F_(k+1)), all orbits are full, and taking the k-th
iterate of CA -> (CA)B, B -> CA (k>=1), with B as one, gives a
distinguished necklace with d ones. Its expanded prefix has
2j+d=F_(k+3) color cells. On odd circles the reflection through
the mark fixes only that position and pairs every other position,
so the marked bit must equal d mod 2 in every blue (fixed) word.
At (d,j)=(8,13), all 210 blue words are old, whereas at (21,34)
all 8,436,285 are new. For even n and odd d, exactly one of
two fixed positions must be selected, and old and new blue
populations are equal. This is the same equality-on-pairs
test as a tiling reflection, not an identification with actual
tournament line counts.

The pair count has polynomial (1+z)^f(1+z^2)^h with f fixed
positions and h pairs. At z=1 this is 2^(f+h). For bounded f and
h tending to infinity, at z=t/sqrt(h) it tends to exp(t^2);
individual positions require scale z=t/n for exp(t) in the
unrestricted polynomial (1+z)^n. That mismatch is caused by the
two distinct sizes of independent choices.
