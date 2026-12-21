# The unique step down from 63 and the 24-step return through 113 and 127

**PROVED with finite-exact core enumeration.** Let \(H(T)\) count
ordinary directed Hamilton paths of a finite tournament, and join
boards by reversal of a single arc. Every board at 63 has **exactly
one** arc taking it to 61. Conversely some boards at 61 have no
such neighbor. The ones that can step to 63 and the ones that can
step to 113 are disjoint, even allowing arbitrary singleton padding.

Keep just transitions \(61\leftrightarrow113\leftrightarrow127\)
on strong eight-name boards and omit isolated vertices. Up to
relabeling this is an eight-cycle. With labels retained, every
component is a **24-cycle**. Each 113 to 127 reversal on tournaments
of *any* order is obtained here up to padding. A copy of the regular
five-tournament distinguishes the two intermediate 113 readings at
each participating 127.

## Why the finite search suffices at all orders

Use the [strong-order results and odd-cycle formula](../05-knowledge/results/chanpak_strong_orders_odd_moore_packing_20261209.md).
The strong components are totally ordered and their path counts
multiply. Each nonsingleton contributes at least three. At 61, 113,
127 primality gives one nonsingleton core. At 63 this follows from
the exclusion of 7 and 21 by
[THM-1370, H-spectrum omits 7 and 21](../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md).
The rest consists of singleton vertices before and after the core.
The strong bound \(H\ge5^{(n-1)/3}\) cited in the strong-order note
gives core orders at most \(8,8,9,10\) at \(61,63,113,127\)
respectively. Orders below five are too small by the factorial bound.

For any of these **increasing** transitions the reversed pair must
lie in the target core. Otherwise that core was already induced in
the source, impossible since every directed path on an induced set
extends by inserting the remaining names in fixed order, preserving
its relative order. The source restricted to the target core contains
its entire nonsingleton component. Indeed all edges across the target
component boundaries are unchanged and point forward, so no source
cycle can cross them. If this component lay outside the target core,
only singleton components would be available there.

Consequently it suffices to enumerate source cores up to order nine,
add every possible split of singleton padding up to the **target**
order bound, and try one reversal. With extra names inside the
proposed target core the pair has to touch the added names, or
they remain separate. Arbitrary further exterior padding leaves the
two heights unchanged.

The [checker](../04-computation/experiments/chanpak_61_63_transition.py)
uses the 6, 35, 353, 6008 and 178133 strong representatives at orders
five through nine respectively. With one row per starting isomorphism
class it counts **arcs** to the next height. The source counts are

| \(H\) | Order 7 | Order 8 | Order 9 |
|---:|---:|---:|---:|
|61|1|4|0|
|63|0|2|0|
|113|4|8|2|

There are no sources at five or six. At order eight the totals for
\(61\to63,61\to113,113\to127\) without padding are respectively
**2, 4, 4**. Both representatives at 63 have just one reversal down
to 61. The only additional transitions use an order-eight 61 core
and one singleton to reach a strong order-nine 113. There are two,
related by converse. For example append a sink 8 to \(B\) below and
reverse \(78\). This extension cannot continue to 127 by one reversal.
These counts include converse separately.

## One triangle changes 61 to 63

Use zero-based labels, with bit \(j\) in row \(i\) recording \(i\to j\).
Take
\[
          A=(238,252,248,240,33,192,144,16).
\]
Its apex 4 above the ordered chain \(0,1,2,3,5,6,7\) has word
\(1000100\). Reversing \(34\) makes it \(1001100\).
By the [one-apex inversion formula](euler-chan-pak-one-apex-mersenne-height.md)
this loses one distance-three inversion and gains inversions at
distances two and three. The matching distance-three contributions
cancel at every cycle length, leaving one extra triangle by the
[unit-step formula](../05-knowledge/results/chanpak_fringe_invariants_20261117/UNIT_SEAM.md).
All cycles contain the apex. Thus the packing polynomial goes from
\(1+30z\) to \(1+31z\), the binary counts from 61 to 63 and the
ternary counts from 91 to 94. The reverse arc is the unique descent.
The board and its converse account for both edges. Reversing
\(34,26,34,26\) returns to the labeled start at heights
\(61,63,127,127,61\).

## The other 61 and two different gains of fourteen

Take
\[
 B=(154,252,249,240,224,193,1,64).
\]
Reverse \(14,45,04,14\) in that order. The table records counts of
directed cycles of each odd length up to cyclic shift, the number
\(d\) of disjoint unordered pairs of such cycles, and the number
of regular induced five-name sets \(R\). Write \(c=c_3+c_5+c_7\).
There is no room for three cycles, so \(H=1+2c+4d\) and the ternary
evaluation is \(H_3=1+3c+9d\).

| State | \(H\) | \(c_3\) | \(c_5\) | \(c_7\) | \(d\) | \(H_3\) | \(R\) |
|---|---:|---:|---:|---:|---:|---:|---:|
| \(B\) |61|8|17|5|0|91|0|
| \(B_1\) |113|10|24|12|5|184|0|
| \(B_2\) |127|10|23|14|8|214|0|
| \(B_3\) |113|10|20|10|8|193|1|
| \(B_4\) |61|8|17|5|0|91|0|

The two incoming arrows to \(B_2\) gain fourteen as
\(2\cdot1+4\cdot3\) and \(2\cdot7+4\cdot0\). They gain 30 and 21
on the ternary read. Only \(B_3\) has a regular five-set,
\(\{0,1,3,4,5\}\). This gives an intrinsic distinction using the
[regular five-tournament of the seven-class quotient](tournament-five-chan-pak-odd-cycles.md).
The 61 classes of this walk differ from those of the unit step in
their cycle lengths even though the full univariate packing polynomial
at 61 is the same.

## The retained root and the return permutation

Direct substitution gives
\[
 B_4=\sigma(B^{\rm op}),\qquad
 \sigma=(1\,6)(2\,7)(3\,4\,5),
\]
fixing 0. Transport the four moves in block \(j\) by \(\sigma^j\).
The endpoints are \(\sigma^j(B^{\mathrm{op}^j})\), where the
exponent on converse is taken modulo two. Each of \(B,B_1,B_2,B_3\)
is rigid and distinct from its own converse by checking all \(8!\)
permutations. Their profiles distinguish the four positions. Thus
there are eight different classes before returning, and the block
return after eight moves is the order-three permutation \(\sigma^2\).
The exact labeled return takes 24 moves.

The walk and its converse use all four edges at each of the two
height changes in the core census. Rigidity makes each incident
choice unique for its specified neighboring class. Thus on a fixed
eight-name set there are \(8\cdot8!/24=13440\) labeled cycles.
As XORs of edge masks the net changes over the first three blocks
are \(04+45,05+35,03+34\). Each has a private edge at root 0.
The next three repeat these masks, cancelling them. Forgetting the
names collapses the three-step permutation and shortens the return.

The prime [gap from 113 to 127](gilbreath_opposite_staircases_causal_source_exception_20261213.md)
has the same endpoints. Its cell updates use adjacent absolute
differences. There is no inferred identification of its endpoints
with the two tournaments.

## Reproduction

With nauty's **gentourng**, a C++17 compiler and Python on the path,
run the following from the repository root. The
[subset recurrence](../04-computation/experiments/chanpak_61_63_cores.cpp)
is built in a temporary directory. It counts paths by initial vertex,
stopping when any subset exceeds 113 by induced monotonicity.
Python computes the targets without that cutoff and independently
counts cycles by starting at the minimum label.

    python3 -B 04-computation/experiments/chanpak_61_63_transition.py
