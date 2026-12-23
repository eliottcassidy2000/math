# A Hamiltonian path can keep its five chords and recover an affine lift

**PROVED with finite-exact certificates.** Each of the
[42 open Hamiltonian paths and 10 cycles](tournament-five-gaussian-ternary-ladder.md)
determines an affine marking. Keep that marking and all five
comparisons on its complementary pentagon. Editing at most **one**
side arrow per open path and **three** per cycle suffices to obtain
a bijection onto the 42 rigid and 10 symmetric affine lifts,
respectively. Both bounds are sharp. The edited tournament need
no longer carry the original directed path.

Converse gives a sharper test of naturality. Count a failure at
each input on which applying converse before or after the map
gives different results. Count a split violation for an open path
sent to a symmetric lift or a cycle sent to a rigid lift. The
following optima all preserve the five chords.

| First requirement | Second requirement | Least total edits | Converse failures | Split violations |
|---|---|---:|---:|---:|
| Exact split | Minimize edits, then failures | 41 | 10 | 0 |
| Exact split | Minimize failures, then edits | 44 | 4 | 0 |
| Exact converse | Minimize split violations, then edits | 40 | 0 | 4 |

The map is natural under renaming **with roots transported**.
The construction exhibits multiple valid schedules. It does not
distinguish a unique choice among them by symmetry.

## Why the extra phase is needed

Take one representative per ordinary class and count all the
Hamiltonian objects on it, identifying cyclic rotations for cycles.
An unmarked rule invariant under renaming cannot be injective.
Automorphisms of the chosen representative act on its objects,
and taking orbits gives only 32 open paths and eight cycles.
The [paired-object construction](tournament-five-canonical-hamiltonian-pairs.md)
gives another way to retain the missing information.

Use a root in the cyclic triple of each of the four classes with
automorphism group of order three. Also use a root in the regular
five. These are the only nonrigid classes by the
[marking count](tournament-five-gaussian-diameter-pairing.md).
There are \(3^4\cdot5=405\) possible simultaneous choices, necessary
in the following sense. The product of the five automorphism
groups acts faithfully on the disjoint union of objects. A
simultaneous choice allowing an invariant injection must have
trivial stabilizer in this product, so its orbit has size 405.
Our roots attain that bound. On taking converse transport the
roots as well. If a specific identification with a converse
representative has already been fixed, the roots must correspond
under that identification.

Give a path consecutive positions \(0,1,2,3,4\). For a cycle
take positions modulo rotation. In these coordinates the step-one
word of comparison bits is \(11110\) on open paths and \(11111\)
on cycles. Put
\[
                  w_i=[\,i\ \text{beats}\ i+2\,]\quad(i\bmod5).
\]
Use the least rotation of \(w\) for a cycle. This accounts for
\(2^5=32\) words and \((32+4\cdot2)/5=8\) necklaces.

The multiplicities are recovered by a phase \(z\).

* In a linear placement of the cyclic triple, the three consecutive
  vertices of the triple occur in cyclic order on the open path.
  In the strong expansion, the two outside singletons occur
  consecutively around each cycle, again leaving the triple
  consecutive. Measure the middle of the triple from its root
  along the directed triple, with values in \(\mathbb Z/3\).
* In the regular five the open paths form one orbit of length
  five. Measure the middle of the path from the root around the
  unique directed pentagon whose edges leave a transitive triple
  after deleting their endpoints. This is the step-one shore in
  the [regular model](tournament-five-chan-pak-odd-cycles.md).
  The other shore leaves cyclic triples. Both directed cycles
  of this board are already distinct necklaces.
* Set \(z=0\) for objects of multiplicity one.

This gives the source coordinates \((c,w,z)\), where \(c=0\)
means open and \(c=1\) means cyclic. The repeated open words are \(01100,10100,11000\) of multiplicity three, together
with \(01011\) of multiplicity five. The only repeated cycle
necklace is \(00101\) of multiplicity three. Each free orbit
takes all its phases once. Converse reverses the path and all
arrows, taking \(w_i\) to \(w_{2-i}\) and \(z\) to \(-z\), with
rotation normalization again for cycles. Write \(R\) for this
involution.

## Keeping the marking

The ordered pentagon selects a vertex of the exceptional
[\(K_6\)](tournament-five-petersen-circulation.md), the pair of
complementary pentagons on these names. Positions are taken
modulo translation and the multiplier two, which exchanges the
two shores and squares to negation. This is the Gaussian
quarter-turn modulo five. Form the target code of a tournament
by minimizing its integer mask under these twenty changes of
coordinates. A bit in positions \(01,02,03,04,12,13,14,23,24,34\),
from least significant upward, means that the smaller name wins.
Write \(D\) for converse on target codes.

For source \(i\) and target \(t\), define \(C(i,t)\) by trying
the 32 subsets of the step-one pentagon, toggling those arrows
only and computing the target code. Take the minimum size of a
successful subset, or infinity if none works. Thus all five
step-two bits are preserved in the original coordinates. The
action on the output may forget which shore was used.
Conjugating a choice of edits proves \(C(Ri,Dt)=C(i,t)\).

Here is an explicit least-edit bijection. Look up the target mask
in the indicated row, indexing from zero within each population
in increasing lexicographic order of \((w,z)\). Its inverse is
the position of the given mask in that same table. To exhibit
the actual edits, take any minimizing subset in the rule above.

~~~text
open
  8 24 102 138 13 61 26 25 43 89 41 44 57 154
153 99  16   3 137 60  9 28  4 20  7 103  1 83
 33 21  59  12  18 130 10  6 45 70  0  71 29 42
cycle
 76 105 2 5 17 152 22 27 11 40
~~~

The [checker](../04-computation/experiments/tournament_five_hamiltonian_affine_edits.py)
constructs the other two schedules by the matching rules below.
It prints all three tables in the same order. All tie choices use
position data and finite codes. The matching condition has
geometric content independent of the order used for ties.

## The open lower bound is another 52

Let \(a\) count how many of the two pentagons have absolute
signed sum three, equivalently one dissenting arrow in the
better direction. Each open path contributes one from its path
shore. Among the 32 words precisely ten have weight one or four.
None is repeated. Thus the input total is **52**.

On the target side all 52 lifts together have 32 such incidences.
Indeed each of the 32 unphased words marks exactly one dissenting
shore with a distinguished forward order starting just after the
dissent. An automorphism interchanging shores would have even
order, impossible for a tournament. On the symmetric lifts there
are four incidences, one for each distinct repeated open word.
This leaves 28 on the rigid lifts. A change of one arrow affects
at most one shore, so every split bijection costs at least
\(52-28=24\) open edits. The displayed assignment attains it,
with 18 unchanged and 24 single edits.

More precisely a single flip of the open side changes its initial
score three to a score of one or five. Additional flips cannot
reduce the count of score-three shores by more than one in total. Consequently the nonnegative
integer
\[
              e(i,t)=C(i,t)-a(i)+a(t)
\]
is zero exactly for the zero- and one-edit choices. At total 24
all rows must have \(e=0\). Their incidence matrix has permanent
285,742,080. Here and below we count assignments of target lifts,
without distinguishing multiple edit subsets giving the same lift.

## Converse and the sharp correction

The fixed counts under the two involutions are

| | Open or rigid | Cycle or symmetric |
|---|---:|---:|
| \(R\) | 8 | 8 |
| \(D\) | 10 | 6 |

The source counts follow by reflection of five bits and necklaces,
with one fixed phase on each fixed word. For the targets each
of the eight self-converse ordinary types has exactly two fixed
lifts by the [double-transposition proof](tournament-five-gaussian-phase-squares.md).
Five such types are rigid. Hence an exact split requires two
failures per side. An exact intertwining requires at least two
fixed cycles sent to rigid lifts and two open objects sent the
other way.

For opens at cost 24 the fixed input \(w=10100,z=0\) can only
reach targets \(1,7,33,83\), none fixed. If \(s\) fixed inputs
go to moving targets, then \(s+2\) moving inputs go to fixed
targets. For \(s\ge2\) this gives at least six failures. For
\(s=1\) the other member of the occupied target pair is also a
failure. This proves the bound five attained by the table.

To have only two failures, one source pair must map to two
fixed targets. All other pairs and fixed points match in kind.
The displayed special input must now spend at least one extra
unit. At cost 25 this consumes all the excess. Enumerate which
pair breaks and which two fixed images it uses. Match the
remaining fixed points with \(e=0\) except for that one input,
and match the intact pairs with \(e=0\), counting both possible
orientations when allowed. Exactly three pairs can break, each
joining \(01100\) to \(11000\) at opposite phases. The two fixed
targets are always \(3,10\). Each choice has one completion of
the fixed points and 640 of the pairs. Including the order of
the two targets gives \(3\cdot2\cdot640=3840\) schedules.
This is also the number of labeled open Hamiltonian paths over
all labeled five-tournaments, \(5!\,2^5\). No identification
between these two counts is assumed.

For cycles, at radius two the four symmetric targets
\(2,11,17,27\) have only three possible sources between them,
violating Hall's condition. At radius three there are 336
assignments, and allowing all five flips gives 1,344.
Full enumeration gives 24 assignments at minimum cost 17,
sixteen with five converse failures and eight with six. The
minimum at two failures is 19, with sixteen assignments. These
figures imply both exact-split rows of the first table.

Finally impose exact converse and exactly four split violations.
On fixed points forbid open-to-symmetric assignments. On moving
pairs forbid cycle-to-rigid assignments. These restrictions are
necessary and sufficient by the fixed counts. Solve the two
resulting square matching problems independently. For pairs use
the smaller of \(C(i,t)\) and \(C(i,Dt)\) and count orientations
separately. The resulting costs are per orbit representative.

| Orbit size | Order of matrix | Minimum | Optimal assignments |
|---:|---:|---:|---:|
|1|16|16|10|
|2|18|12|3,840|

This yields \(16+2\cdot12=40\) edits in 38,400 ways. The four
violations count objects sent across the split. The two schedules
can also differ within each part.

**FINITE-EXACT method.** The checker uses all 1,024 boards,
120 permutations and twenty affine changes. It independently
constructs the source multiset from Hamiltonian orders on one
representative per type. To count matchings it selects a row or
column with fewest choices and sums the counts after deleting
each possible matched pair, multiplying by orientation counts.
For the last table it computes integer potentials \(u_i,v_j\)
with \(u_i+v_j\le C_{ij}\) on the orbit matrix, then counts
perfect matchings using only equality entries. A positive
count proves the lower bound from the sum of the potentials
is attained. Forbidden entries have cost 1000 and are excluded
from the equality count.

## A uniform four exceptions along the ladder

Use the [ternary suffixes](tournament-five-gaussian-ternary-ladder.md)
of length \(j\), one start in each appended cyclic triangle. Write
their digits as \(-1,0,1\) about the chosen center, so converse
negates the suffix. Work with a partial rotation quotient on the
base block alone, carrying the suffix unchanged to the output.
There are \(42\cdot3^j\) and \(10\cdot3^j\) objects in the two
parts. No assumption about the ordinary Hamiltonian spectrum at
\(7\cdot3^j\) is involved.

Let \(F\) be the displayed cheap assignment. On suffixes whose
first nonzero digit is positive use \(F\), and on negative ones
use \(DFR\). The two suffixes thus correspond exactly under
converse. On the all-zero suffix use the second or third schedule.
For an exact split this gives exactly four converse failures
at cost \(41\cdot3^j+3\). For exact converse it gives exactly
four split violations at cost \(41\cdot3^j-1\). Both bounds
on exceptions and both costs at those bounds are sharp among
suffix-preserving maps. The zero suffix alone forces the base
bound. All other suffixes must therefore respect the split, each
at cost at least 41.

This construction allows changing the base assignment when the
first nonzero digit appears. If the assignments must commute with
deleting the last digit at every depth, the base image is constant
over all descendants of a base object. Then each base failure or
violation propagates to every suffix, giving a sharp minimum of
\(4\cdot3^j\) exceptions under the corresponding exact requirement.

## Replay

    python3 -B 04-computation/experiments/tournament_five_hamiltonian_affine_edits.py
    python3 -OB 04-computation/experiments/tournament_five_hamiltonian_affine_edits.py
