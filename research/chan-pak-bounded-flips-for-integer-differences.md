# Counting by a marked arc with at most four old flips per successor

**PROVED.** There is an infinite sequence of strong marked
tournaments \(T_n\), \(n=0,1,\ldots\), with one designated arc \(e\).
Let \(T_n^e\) reverse just that arc. Both counts are at least 23.
They satisfy
\[
                   \frac{H(T_n^e)-H(T_n)}2=n .
\]
The successor uses at most **four** flips of existing arcs incident
to the same apex, plus at most one pair of new vertices. Every
tournament has order \(O(\log(n+2))\) and both counts are
\(O((n+1)^2)\). Four is optimal in the aligned two-word convention
below. No conversion to a single prescribed ordinary count is
assumed.

## What operation gives the natural numbers?

For the exact [Chan–Pak target](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17)
one would use the set
\[
          \mathcal A=\{(H(T)-23)/2:H(T)\ge23\}.
\]
Since the odd values below 23 other than 7 and 21 are realized
and [THM-1370](../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md)
excludes the latter two, the conjecture asks whether
\(\mathcal A=\mathbf N_0\). For example the single reversed extreme
edge gives \(3,5,9,17\), the five-name census gives
\(11,13,15\), and the word \(11010\) gives 19. The empty or
transitive choice gives one. Adding vertices alone cannot implement
successor. The [forced shuffle](../05-knowledge/results/session214_chan_pak_combined_proof_20261107/forced-shuffle/PROOF.md)
bounds every positive induced increase from \(h\) below by
\((h+1)/2\), whereas successor costs two.

The ordinal sum \(\to\) orients every comparison from one input
to the other. A path is precisely a concatenation of paths, so
it implements multiplication. On the coordinates of \(\mathcal A\)
the operation is \(a,b\mapsto253+23(a+b)+2ab\). Repeated equal
blocks implement positive powers. The identity
\(1+3+5=9\) can be read literally on two ordered copies of the
directed triangle. Label each component's three paths by its
initial vertex in a chosen order. The three successive squares
of path pairs have differences \(1,3,5\). More generally any
\(h\)-path tournament repeated twice gives the layers
\(2i-1\) for \(1\le i\le h\) by the larger path index. The layers
themselves need not be tournament counts. At \(i=4\) the layer
has seven elements. At the triangle scale the same three by
three index square has diagonal lengths \(1,2,3,2,1\), giving
[the binary torsion layers](chan-pak-disjoint-triangle-cost.md)
of sizes \(5,3,1\) in the diagonal doubling presentation.

There is an exact reason to compare powers in the opposite order.
For \(a,b>0\), the sign of \(b\log a-a\log b\) compares both
\(a^b,b^a\) and the normalized rates \(\log a/a,\log b/b\).
Since \(\log x/x\) is strictly decreasing past \(e\),
\(e^\pi>\pi^e\), and \(3^5>5^3\). Realization cost changes
the denominator. With a directed triangle and a strong four
as building blocks, at twelve vertices one gets \(3^4<5^3\).
Indeed \(\log5/4>\log3/3\), so for a fixed vertex budget
exchanging four triangles for three strong fours strictly
increases the product while preserving the order. This is a
comparison of growth rates. Products alone cannot reach a new
prime beyond their factors.

## The exact response at the central arc

Orient a transitive word forward and insert an apex with a one
for each win. Write \(G\) for its path count, computed by the
[one-apex recurrence](chan-pak-intersecting-triangle-cores.md).
Use the word
\[
              A\ d\ \operatorname{revcomp}(B),
\]
where \(A,B\) are equal-width binary words with leading one and
trailing zero. Use the same letters for their integer values.
The marked bit is \(d\). Both orientations are strong since
the apex can lead into the first vertex and return from the last.
Then
\[
 \begin{aligned}
        C &=G(A)+G(B)-1+2AB,\\
        H_0&=C+A,\qquad H_1=C+B .
 \end{aligned}
\]
Indeed the internal inversion weights are unchanged under reverse
complement. A crossing inversion with endpoints at offsets \(i,j\)
from the seam, starting at zero on each flank, contributes
\(2^{i+j+1}\) by choosing an even subset of the intermediate
vertices and using the two colors. The central bit contributes
\(A\) or \(B\), respectively. Neither of the two possible
distance-one corrections occurs since both inputs are even.

This isolates the missing information for the ordinary-count
problem. Diagonal translation by \(-C\) on two readings removes
a common term of quadratic size. An operation on tournaments
performing the required subtraction would need its own proof.
A strict consequence of this formula is that even in this family
two boards can have the same difference but different ordinary
heights. For \(A=B=4\) and \(A=B=8\) the difference vanishes
in both cases.

## A bounded successor rule

Use finitely supported digits \(d_i\in\{-1,0,1\}\), with
\(n=\sum d_i2^i\). Maintain the invariant that between any two
positive digits there is a negative digit. Write \(P,M\) for
the masks of positive and negative digits, so \(n=P-M\).
Start with all digits zero.

Read the first nonzero digit from the low end. If it is positive
at \(i\), perform
\[
             d_i\gets -1,\qquad d_{i+1}\gets d_{i+1}+1.
\]
Then in **all** cases add one to \(d_0\). The first move costs
nothing in value since \(2\cdot2^i=2^{i+1}\). The next higher
digit could not have been positive, so the replacement is legal.
If it becomes positive, the old invariant separates it from the
next higher positive. A new low positive is separated from that
one by the newly negative place, or by the preexisting first
negative in the case without a carry. When \(i=0\) the low
digit finishes at zero. This proves the invariant by induction.

Reserve a common high bit at \(k\), initially one as an index.
Keep \(k\) strictly above all occupied indices, increasing it
by one only when the carry reaches that guard. Set
\[
             A=2(2^k+M),\qquad B=2(2^k+P).
\]
Each word has width \(k+2\). Thus \((H_1-H_0)/2=n\).
Both counts exceed 23 already from \(2AB\ge32\). A sign reversal
costs two changes of old comparisons, raising the next digit by
one costs one, and the final increment costs one. When the guard
moves, insert a winning contact at the beginning and a losing
contact at the end, with the chain arcs forward. In the former
guard position two one bits become a single positive bit, still
only one flip. Common positions of the old word keep their names
and the center stays marked.

On first reaching a new high digit \(i+1\), before the update the
first nonzero digit was \(+1\) at \(i\), with none higher.
Hence that step starts at \(n=2^i\). This proves \(2^k\le4(n+1)\)
at every stage. The word and apex together have \(2k+6\)
vertices, and the displayed count formula gives the quadratic
bound using \(G(A)\le A+1\) and similarly for \(B\).

**Sharpness within the convention.** Allow changes of contacts at
fixed binary place values and addition or deletion of matching
outer bit pairs of zero net contribution. Keep the marked contact
and the low zeros fixed. At most three flips would express each
increment as a sum of at most three signed powers of two totaling
one. Any term of magnitude eight or more must cancel with its
opposite. Indeed a unit term is necessary, and the remaining two
terms sum to zero or two. A term of magnitude at least eight cannot
participate in a two-term sum of two. Thus the high contribution
could never change. The three low places have bounded total value,
so counting forever is impossible. This does not price arbitrary
changes of the marker, reordering, or insertions shifting old digits.

## Reproduction

The [checker](../04-computation/experiments/chan_pak_bounded_flips_for_integer_differences.py)
tests actual path counts by an independent subset recursion for
both signs at every pair of guarded words at \(k=1,2\), then
checks 16,384 successors, the guard moves, the count bounds,
and the small signed-power obstruction.

    python3 -B 04-computation/experiments/chan_pak_bounded_flips_for_integer_differences.py
    python3 -OB 04-computation/experiments/chan_pak_bounded_flips_for_integer_differences.py
