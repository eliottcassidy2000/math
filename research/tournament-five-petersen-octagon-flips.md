# Petersen octagon reversals distinguish the twelve tournaments with one three-valued correction

**PROVED with a finite-exact census.** Label the five names by
\(\mathbb F_5\). Project the girth cycles of any of the
[21 repaired 125 charts](shannon-125-self-dual-petersen-lee-diameter-12.md)
to the Petersen graph. Reverse the tournament arcs indexed by the
visited Petersen vertices. For each of the six choices of affine
coordinates up to affine change, count distinct reachable transitive
tournaments, allowing zero moves. Let \(H\) be the sum. Then
\[
             (H,\ \#\mathrm{sources}-\#\mathrm{sinks})
\]
identifies the ordinary isomorphism class. Even recording every
destination class with multiplicity in place of the transitive
count leaves a triple unresolved, so three correction values are
necessary. This construction uses the same projected cycles at
all 21 charts. It does not explain the numerical diameter by a
count of isomorphism classes.

## One chart and its four component types

Use the [marked cover](shannon-27-125-petersen-cubic-lift-girth-duality.md)
with \(k\equiv2\bmod5\). Identify the outer and inner vertices at
\(i\bmod5\) with the pairs \(\{i-1,i+1\}\) and \(\{i-2,i+2\}\)
respectively. Adjacency is disjointness. Write \(D_i\) for the
two pairs on spoke \(i\), and \(J\) for all ten pairs. The commuting
octagon from \(j\) visits both shores at \(j,j+1,j+k,j+k+1\).
Modulo five this omits just spoke \(j+4\). Thus its reversal mask
is \(g_{j+4}=J\setminus D_{j+4}\). Each of five masks occurs
25 times. Equivalently, reverse every arc and then make a
[matching flip](../05-knowledge/results/riemann_tournament_dictionary_matching_flip_petersen_20261211.md).

In the binary space of arc sets the \(D_i\) partition \(J\).
The \(g_i\) generate the 16 even unions of spokes, denoted \(U\),
with only the all-five relation. The 1,024 labeled tournaments
split into 64 components, each a 5-cube modulo antipodes, of
diameter two. Each move toggles all outdegree parities except
the omitted name's. These five parity changes have just the same
relation, so every component has exactly one all-even tournament.

The frame stabilizer is precisely the affine group of order 20.
Each \(D_i\) specifies its omitted name \(i\), hence its pair
midpoints, and preserving all midpoints forces an affine map
by the recurrence \(f(i+1)=2f(i)-f(i-1)\). Conversely every
affine map works. There are \(120/20=6\) frames.

Classify the 64 components under the frame stabilizer by their
all-even representatives. A source forces the four remaining
outdegrees to be \(0,2,2,2\) by their sum, and a sink gives
the converse. This gives a source and a sink around a directed
triangle. Normalizing that ordered pair to \(0,1\) leaves two
triangle orientations, hence two orbits of 20. Otherwise all
degrees are two. The regular tournament is unique up to labeling,
with automorphism group a cyclic five. Indeed the two outneighbors
and two inneighbors of a fixed vertex are each ordered by their
arc, and the remaining cross arcs are forced by degrees. The
circulant with steps \(1,2\) realizes it and admits all translations.
Of its 24 labelings, four are translation invariant in this
frame, choosing one sign each for steps 1 and 2. Multiplication
by two cycles them. Every other labeling has trivial affine
stabilizer because the only affine subgroup of order five is the
translation group. This gives the last orbits of 4 and 20.

## The class calculation

Write \(C_{ij}\) for the number of destinations of class \(j\)
from a fixed labeled source of class \(i\), summing the 16 states
in each frame separately. This sum descends to unlabeled classes.
For one fixed frame even a regular source can give destination
indices \(7,7,7,7,7\) or \(6,6,7,7,7\) on its five single moves.

**FINITE-EXACT.** The representative is the least integer mask
under relabeling. Bits from low to high follow lexicographic pairs
and one means the smaller name beats the larger. Write \(L_i\)
for the number of labelings. The first column of \(C\) is \(H\).

| Index | Mask | Sorted scores | \(L_i\) | \(H\) | Sources minus sinks |
|---:|---:|:---:|---:|---:|---:|
|0|0|01234|120|14|0|
|1|11|01333|40|9|−1|
|2|5|02224|40|9|0|
|3|9|02233|120|10|−1|
|4|2|11134|40|9|1|
|5|4|11224|120|10|1|
|6|8|11233|120|11|0|
|7|10|11233|120|13|0|
|8|12|12223|120|8|0|
|9|40|12223|40|18|0|
|10|41|12223|120|12|0|
|11|76|22222|24|15|0|

The four component profiles \(v_a\), one digit per class in table
order, are \(111212124100,\ 200303231011,\ 211111301050,\ 500000050501\),
with multiplicities \(n_a=20,20,20,4\) respectively. Double counting
ordered source and destination pairs in a common component gives
\[
                  L_i C_{ij}=6\sum_a n_a v_{ai}v_{aj}.
\]
This recovers all rows. The only repeated rows are the triple
\(1,2,4\) and the pair \(3,5\). The matrix is similar to a positive
semidefinite matrix of rank at most four. Its nonzero eigenvalues
are \(96,32,16,16\), as verified by the first four power sums.

For an independent count, a sum of two distinct masks is a union
of two spokes, hence an alternating Hamilton path on five names.
The degrees are \(1,1,2,2,2\), and a separate alternating cycle
would require four other vertices. Across all six frames every
unoriented path occurs once and every two-edge matching occurs
twice, by symmetry and the totals \(60\) and \(30\). Consequently
\(H\) equals six times the transitivity indicator, plus twice the
number of matching reversals giving a transitive tournament, plus
the number of Hamilton-path reversals giving one. Here transitivity
is invariant under converse.

## Relation to vertex switching

Nonzero cuts are four-edge stars or six-edge complete bipartite
graphs. Neither is a nonzero element of \(U\). Consequently adding
all vertex switches to one component reaches 256 labeled states.
The two remaining bits are the parities of disagreements against
the oriented step-one and step-two pentagons. Indeed cuts meet
cycles evenly, and every mask in \(U\) uses an even number of
edges on each pentagon. These two independent bits therefore
describe the four cosets exactly. Multiplying names by two acts
on these bits by \((a,b)\mapsto(1+b,a)\) modulo two, cycling the
four sectors. By direct count 384 labeled tournaments are equivalent by
switching to a transitive tournament. They
meet each sector in 96 states and each original component in six,
since expansion by the 16 cuts is disjoint and preserves this property.

Run the [checker](../04-computation/experiments/tournament_five_petersen_octagon_flips.py)
from the repository root. It evaluates every labeled tournament
in all six frames, the path and matching formula, all four profiles,
and each of the 125 commuting squares in each repaired chart.

    python3 -B 04-computation/experiments/tournament_five_petersen_octagon_flips.py
