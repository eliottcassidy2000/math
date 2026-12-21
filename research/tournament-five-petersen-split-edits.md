# Twelve geodesic splits, ten local edits, and the five-vertex tournaments

**PROVED with a finite-exact classification.** The two lists of
positive-outer diameter paths on \(G(125,57)\), with lengths seven
and five, can be labeled by all twelve tournament classes, each
exactly once. The following three requirements select a **unique
schedule of ten arc flips** and two assignments of classes, exchanged
by tournament reversal.

1. Slots with the same first-spoke residue modulo five in one list
   are paired by reversal. Singleton slots are self-converse.
2. Advancing one slot in either list changes a labeled tournament
   by flipping one edge in the projected quadrangle of that move.
3. Over both lists each of the ten comparisons is flipped exactly
   once. Start each list with its own labeled tournament and keep
   its labels fixed throughout.

These are explicit compatibility conditions added to the geometry.
In particular the original undirected graph supplies no tournament
arrows. The uniqueness is for the stated marking, slot order and
choice of representatives.

## The two lists and their ambiguity

Write \(W(x,y,j)\) for the path from \(O_0\) that takes \(j\)
outer steps, crosses a spoke, takes \(y\) signed inner steps, crosses
back and takes \(x-j\) outer steps. The
[Gaussian diameter theorem](tournament-five-petersen-double-cover.md)
gives the two lists
\[
 W(6,-4,j),\quad 0\le j\le6,\qquad
 W(4,6,j),\quad 0\le j\le4 .
\]
They represent outer-to-outer geodesics up to translation and
reversal of travel, with positive outer displacement. Their endpoints
are fixed within each list. The first spoke is at index \(j\), the
second at \(j+57y\). Advancing \(j\) by one moves both spokes
forward by one.

Contract spokes after reducing modulo five. The outer and inner steps
give all ten comparisons of \(K_5\), using increments one and two.
Orient these comparisons as a tournament. The
[diameter response](tournament-five-petersen-diameter.md) counts
horizontal arrows along the traversal minus arrows against it.
Write \(X_i,Y_i\) for the signs in positive outer and inner
directions at \(i\bmod5\). For both lists the response change at
fixed tournament is
\[
 X_j+Y_{j+1}-X_{j+2}-Y_j .
\]
Indeed \(-4\) and \(6\) inner steps both give one positive step
after removing a full turn with the appropriate sign. That turn
has identical sum at every starting residue. Thus the move has
the same four-edge support as the
[octagon reading](tournament-five-petersen-circulation.md) on
\(q_j=(j,j+1,j+3,j+2)\). The edit condition chooses **one**
of these four edges to flip. It does not reverse the entire cycle.

Moving five slots exchanges a full outer turn between the two
ends and leaves the inner start unchanged modulo five. Thus the
response as a linear form is unchanged. In fact equality of
forms within a list occurs exactly at equal first-spoke residues,
as either comparison of the inner coefficients or the checker shows.
The only doubles are \((0,5),(1,6)\) in the first list.
The involution exchanging those doubles has eight fixed slots.
It differs from the geometric half-turn followed by normalizing
travel, which takes \(j\) to \(x-j\) and has only two fixed slots.

**Rigidity of the count.** For a primitive Gaussian chart of odd
norm \(a^2+b^2\) with \(a>b>0,\ a-b\ge3\) in the range of the
linked theorem, the list lengths are
\((a+b+1)/2,(a-b+1)/2\). Retaining the list and reducing the
split modulo five gives eight singleton fibers and two doubles
only if each list covers all five residues, since there are ten
fibers. The two lengths are unequal, at least five, and sum to
twelve. They must be seven and five. This forces \(a=11,b=2\).
For example \((11,8)\) gives the same diameter twelve, but lengths
ten and two yield five doubles and two singletons.

## The full schedule

Index pairs in order \(01,02,03,04,12,13,14,23,24,34\) from bit
zero upward. A set bit means the lower label wins. A class is
the least integer mask over the 120 permutations. This bit order
is specified here to make every edit directly reproducible.

| List | Initial mask | Flip these pairs in order | Successive class masks |
|---|---:|---|---|
| \(6,-4\) | 585 | 02, 13, 04, 14, 12, 01 | 4, 2, 10, 12, 8, 9, 11 |
| \(4,6\) | 76 | 23, 34, 24, 03 | 76, 41, 40, 5, 0 |

Changing 585 to its converse 438 changes the first list of
classes to \(9,11,10,12,8,4,2\). The second list is unchanged
at the class level for initial masks \(76,105,918,947\).
All eight combinations work and exhaust the labeled choices.
In particular the seven-slot list contains both nontrivial
converse pairs \(4\leftrightarrow9,\ 2\leftrightarrow11\).
On the five-slot list the regular tournament reaches the
transitive tournament in four flips.

## Exhaustion and the cost of losing the edge names

**FINITE-EXACT.** Canonicalize all \(2^{10}\) orientations.
There are eight fixed classes and two converse pairs.
For classes \(U,V\), let \(m(U,V)\) count arcs in a given board
of class \(U\) whose individual reversal gives class \(V\).
Any relabeling carries those arcs bijectively to the corresponding
set in the relabeled board.

There are \(2!\,2^2\,8!=322560\) bijections respecting the split
ambiguities alone. The two double fibers receive the two pairs in
either order and either orientation. The fixed classes permute
freely. Requiring \(m(U,V)>0\) at every successive pair in each
list leaves **48**. For each surviving row, try every labeled
board of its first class and extend one step at a time by each
unused edge of \(q_j\) giving the required next class. Eight
bijections survive if repeated edges are forbidden only within
each row. Requiring disjoint sets of used edges across rows
leaves the two assignments above. No relabeling occurs during a
labeled extension.

For comparison, when the only condition after ambiguity is
class adjacency, a natural symmetric weight is the product of
\(m(U,V)m(V,U)\) over the ten successive pairs. It counts
independent forward and backward edit histories for each list
from fixed labeled endpoints, allowing all ten edges at each
step. The exact distribution is

| Weight | Bijections |
|---:|---:|
| 19,440 | 8 |
| 25,920 | 16 |
| 32,400 | 16 |
| 77,760 | 8 |

The maximum is attained by \( (2,4,12,8,10,11,9)\) and
\((0,5,40,41,76)\), together with independent list reversals
and simultaneous tournament converse. The fully local schedule
has weight 19,440. This difference shows why the actual
quadrangles and named comparisons matter.

Run the [checker](../04-computation/experiments/tournament_five_petersen_split_edits.py)
from the repository root. It also computes the path forms directly
from the horizontal steps, including the negative inner direction.

    python3 -B 04-computation/experiments/tournament_five_petersen_split_edits.py
    python3 -OB 04-computation/experiments/tournament_five_petersen_split_edits.py
