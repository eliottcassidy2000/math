# A square-root threshold for mixed-cycle corrections

**PROVED.** For a tournament let \(I(t)\) be the generating polynomial
of vertex-disjoint directed odd cycle packings by number of cycles,
including the empty packing. The path count is \(H=I(2)\).
Put \(D=I(3)-(3H-1)/2\). Then, with an absolute exponent \(C\),
\[
 \boxed{\#\{h\le X:\exists T,\ H(T)=h,\ 0<D(T)\le L\}
     \ll (1+L)^2(1+\log X)^C}\qquad(X,L\ge2).
\]
This raises the exponent from
[the previous \(0.4556\ldots\)](chan-pak-defect-and-signed-fractions.md)
to **\(1/2\)**. At most \(o(X/\log X)\) targets admit a positive
defect at most \(X^{1/2-\epsilon}\) for fixed \(\epsilon>0\).
In particular, for all but \(o(X/\log X)\) primes up to \(X\),
every realization either has zero defect or exceeds this threshold.
This does not estimate how many primes have a zero-defect realization.
For all odd integers the [zero-defect upper bound](chan-pak-intersecting-triangle-cores.md)
shows that a lower proportion at least \(1-\ln 2\) lacks any
realization at or below the threshold, including zero defect.

This penalizes a proposed construction using a small number of mixed
packings. It leaves unrestricted Chan–Pak **OPEN**. A new ingredient
below is a growth law for **every subset** of a strong tournament,
including subsets that cannot be enlarged one vertex at a time through
strong subtournaments. The other is an accounting of the vertices
made inactive by precisely the triangle used to encode a cycle.

## Induced growth in strong tournaments

For a strong tournament \(B\) of order \(b\) and every nonempty
\(U\subseteq B\),
\[
               H(B)\ \ge\ (3/2)^{b-|U|} H(U).                 \tag{1}
\]
Indeed, while \(U\ne B\), if some outside vertex makes a triangle
with two vertices of \(U\), adjoin it. Its path count multiplier
exceeds \(3/2\) by the
[forced-shuffle theorem](../05-knowledge/results/session214_chan_pak_combined_proof_20261107/forced-shuffle/PROOF.md).
Otherwise every outside vertex fits at a cut of the ordered strong
components of \(U\). Its in-neighbors in \(U\) dominate all its
out-neighbors there, since any opposite arc would complete a triangle.
If all arcs between distinct outside slots point forward, the slots
and old strong components form an ordinal sequence contradicting
strongness of \(B\). Thus choose an earlier occupant \(x\) and
a later \(y\) with \(y\to x\). Write \(J\) for the nonempty interval
of old components between their slots.

Adjoining both preserves all old packings and gives two colors of
the triangle \(x,u,y\) for each \(u\in J\), with all packings of
\(U-u\). The sum \(\sum_{u\in J}H(U-u)\) is at least \(H(U)\).
Factor out the other components and delete the first vertex of each
path of \(J\), retaining its name. Hence the multiplier is at least
three, exceeding \((3/2)^2\). This proves (1) by iteration.

For a general tournament \(R\) let \(z(R)\) count the vertices
in nonsingleton strong components, called active. They are precisely
the vertices on directed triangles. With \(H(\varnothing)=1\),
\[
 \sum_{S\subseteq R}H(S)\ \le\
           H(R)\, 2^{|R|-z(R)} (5/3)^{z(R)}.                \tag{2}
\]
For a strong component of order at least five the empty-set
case of (1) also holds. Indeed it has at least \(5^{(b-1)/3}\) paths by
[Busch's bound, THM-4744](../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md)
and this is at least \((3/2)^b\) for \(b\ge5\).
**At \(b=3\)** the triangle has three paths and
\(1+3+3+3=10\le3(5/3)^3\), so (2) holds there by direct count.
At four the strong minimum is five and \((3/2)^4>5\).
The strong four has two triangles and hence subset total
\(1+4+6+8+5=24\le5(5/3)^4\).
For \(b\ge5\) sum (1) over subsets by the binomial theorem.
Multiply component bounds and use a factor two per singleton.

## Reduction and notation

Discard singleton strong components. Use \(n\) for the remaining
order, \(q\) for the maximum number of disjoint triangles,
\(M=1+D\) and \(l=\log_2 M\). Positive defect means \(q\ge2\).
The [previous reduction](chan-pak-defect-and-signed-fractions.md)
gives \(n\le2\log_2 H\), \(I_{T-A}(3)\le M\) for **every**
triangle \(A\), and \(H\le3D\) if there are two or more components.
Assume from here that \(T\) is strong. In the
[single odd cycle encoding](chan-pak-disjoint-triangle-cost.md),
the part of \(H\) from packings of size at least two is at most
\(4D/3\). Each single odd cycle is recorded using a triangle
\(A\), bounded case data, at most one position, and a path on a
subset of \(T-A\). That encoding does not allow us to prescribe
\(A\). Consequently, if for **every** \(A\) we have
\[
          n-\delta z(T-A)\ \le\ l+O(1),\qquad
          \delta=\log_2(6/5)>13/50,                         \tag{3}
\]
then (2) yields \(H\ll n^4 M^2\), sufficient for counting attainable
integers. For bounded \(q\) we will sometimes count descriptions
instead.

## Large packing number

Here \(q\ge203\). We first need a deletion preserving one named
vertex. In any strong \(B\) with at least 100 disjoint triangles
and named \(v\), some triangle \(D'\) avoids \(v\) and satisfies
\[
                 H(B-D')\gg (5/3)^{|B|}.                    \tag{4}
\]
Choose a maximum packing of \(b\ge100\) triangles, and consider
deleting any of the at least \(b-1\) members avoiding \(v\).
If a deletion leaves at least four active components, two are
strictly between the first and last components. Each contains an
intact packing member, by maximality and strong connectivity of
the remaining packed triangles. Choose one from a middle component
avoiding \(v\). Deleting it instead leaves a strong tournament.
Indeed the restored triangle sends an arc into the first component
and receives one from the last, since \(B\) was strong. All
intermediate survivors lie between these two components.
Busch's bound now gives (4).
Otherwise each deletion leaves at most three active components.
Each original vertex is inactive or removed for at most two
deletions, using its own triangle if packed and any triangle
through it otherwise. Some deletion therefore leaves at least
\((1-2/99)|B|\) active vertices. Apply Busch's bound on at most
three components and use \(5^{97/297}>5/3\).

Fix the encoding triangle \(A\) and write \(R=T-A\). We prove
\[
             M\gg 2^{|R|-z(R)}(5/3)^{z(R)}.                \tag{5}
\]
If \(R\) has at most five components this follows from
\(M\ge H(R)\) and Busch's bound. Otherwise denote its first and
last components by \(F,G\). Choose \(f\in F,g\in G\) so that
there is a path \(g\to A\to f\) with all internal vertices in
\(A\), using at least one such vertex. Such contacts exist by
strongness of \(T\) and connect through the triangle.
Let \(W\) be the union of the intermediate components.

Choose another triangle \(D'\) in \(W\) if possible. If impossible,
at least \(q-3\ge200\) surviving disjoint triangles are in \(F,G\),
so use (4) in the larger packing, protecting the corresponding
\(f\) or \(g\). Denote the three surviving parts after this
deletion by \(F',W',G'\). We have \(|W'|\ge1\), and
\(H(F')H(G')\gg(5/3)^{|F|+|G|}\).

Take any Hamilton word on \(F'\) and retain its suffix starting
at \(f\). On \(G'\) retain the prefix ending at \(g\). Use
the fixed path through \(A\) and one fixed Hamilton word of
any chosen subset of \(W'\) to close a cycle. Fix one word
per subset, with the empty word allowed. Exactly half of all
subsets give odd length. On the unused part of \(F'\) and
separately of \(G'\), choose arbitrary two-colored packings.
All choices can be counted without collisions. The main cycle
is the only cycle meeting \(A\). It identifies the two retained
segments and middle subset. The numbers of unused-word choices
and unused packing choices agree by the path formula on each
complement, so use any fixed bijections there. We obtain
\[
        M\ge H(T-D')\ge 2^{|W'|-1}H(F')H(G').
\]
All singleton components except possibly the two endpoints
are in \(W\). This proves (5), hence (3).

## Fewer than 203 triangles

Use a maximum packing as a core and the transitive order on the
remaining vertices as exterior. A core row is free at a position
if its win word has at least \(6q\) ones before and \(6q\) zeros
after. Write \(r_i\) for the number of free rows there,
\(m=\max_i r_i\) (zero for empty exterior), and
\(E=\sum_i r_i\). By the
[free-row proof](chan-pak-disjoint-triangle-cost.md), \(m\le q\),
the number of descriptions with prescribed free intervals is at most
\((1+n)^{O(1)}2^E\), there are polynomially many interval choices,
and
\[
                 W_0=\sum_i\log_2(1+r_i)\le l+O(\log(n+1)).
\]
All constants are uniform since \(q<203\). If \(m\le5\), use
\(E\le(5/\log_2 6) W_0\) and count descriptions directly.
For any triangle \(D'\), the
[shortest-path bound](chan-pak-defect-and-signed-fractions.md)
summed on the active components of \(T-D'\) gives
\[
                         z(T-D')\le l+O(1).                \tag{6}
\]
Indeed each active component uses a triangle, the total budget
is at most \(q-1\), and their ternary counts multiply.

Assume \(m\ge6\), fix \(m\) rows free at the same position \(j\),
and put
\[
 U=\#\{i:r_i\le1\},\qquad P=\#\{i:r_i\ge5\}.
\]
We prove the two inequalities
\[
  m(n-l)\le U+O(1),\qquad
  (m-4)(n-l)\le z(T-A)-P+O(1)                               \tag{7}
\]
for every encoding triangle \(A\) with \(T-A\) having at least
one inactive vertex.

Here is the common witness construction. In either \(T\) or
\(R=T-A\) take the selected rows still present. Protect the first
one and last zero of each in the remaining exterior. Their
intervals have a common position, even if \(j\) was removed:
one may then take the closest remaining position before \(j\).
For each row choose another one before and zero after that common
position, all endpoints distinct and avoiding every protected
point. Up to two further named vertices can be avoided in choosing
endpoints. Greedy choice works: on either side at least \(6q-4\)
options remain before protections and endpoint choices, and
\(6q-4>4q+2\) since \(q\ge6\).
These disjoint triangles, one per row, lie in the same strong
component. Each row has a triangle with the common position and
an opposite protected endpoint. Every such triangle uses the same
common position.

Delete those chosen triangles individually. Except for boundedly
many selected endpoints, every originally active exterior vertex
remains active in all but at most one deletion. Inside some
protected interval, use that row and its opposite protected
endpoint as a witness. Outside all intervals, the vertex lies
before all of them or after all of them. Its comparisons with
the selected rows are uniform. No witnessing triangle can use
two selected rows, or one selected row and a second exterior
point, since that would require an inversion involving this
position. If a witness uses a selected row and another core
vertex only the deletion of that row can destroy it. If it uses
no selected row it has at most one more exterior vertex and is
again hit at most once.

Apply this argument first in \(T\). Every exterior position with
at least two free rows stays active in every deletion. At least
one of those rows survives, with ample endpoints to make a
triangle through the position. Summing (6) over the \(m\)
deletions proves the first part of (7), absorbing the core
and exceptional endpoints into the constant.

For the second part work in \(R\) with at least \(m-3\) surviving
rows. The first and last components of \(R\) are distinct,
since both an inactive vertex and the row witnesses are present.
Choose \(f,g\) in these components with contacts through \(A\)
as in the large-packing case. Avoid \(f,g\) as endpoints and
omit any chosen triangle meeting them. At most one triangle
must be omitted since all chosen triangles lie in a single
component. Keep \(m-4\) of them. In \(T-D'\) every originally
inactive vertex of \(R\) is now active. Indeed \(f,g\) and the
path through \(A\) close a strong set with every surviving
intermediate singleton, and any singleton endpoint is itself
\(f\) or \(g\). For active exterior vertices use the common
witness argument in \(R\). Those with \(r_i\ge5\) outside \(A\)
stay active at every deletion, since at least one free row
survives removal of \(A\) and the one row of \(D'\), with
enough endpoints left. These positions were active in \(R\)
already. Thus the total loss over the \(m-4\) deletions is at
most \(z(R)-P+O(1)\). Summing (6) proves (7).

If \(R\) has no inactive vertex, (6) gives (3) directly.
If (3) holds for every \(A\), the proof is complete. Otherwise
we may take an \(A\) with \(n-l>\delta z(R)\). For \(m\ge8\)
the second inequality of (7) and \(\delta>1/4\) give
\(n-l\le O(1)\), which already suffices. For \(m=6,7\), put
\(J=\#\{i:r_i\ge2\}\). By (7),
\[
 J+(m-1)(n-l)\le l+O(1),\qquad
 P\le(50/13-(m-4))(n-l)+O(1).
\]
Consequently \(J+c_mP\le l+O(1)\), with
\(c_6=65/24,\ c_7=78/11\). The elementary bound
\[
 r\le\tfrac{23}{15}\log_2(1+r)
      +\tfrac7{15}\big([r\ge2]+c_m[r\ge5]\big)
                  \qquad(0\le r\le m)
\]
is checked by integer powers in the replay. Summation gives
\(E\le2l+O(\log(n+1))\), so count descriptions instead.
Summing over at most \(2\log_2 X\) possible orders proves
the claimed bound.

## Reproduction

The [checker](../04-computation/experiments/chan_pak_mixed_cycle_correction.py)
tests the case constants by rational comparisons, all labeled
strong tournaments through order five with every induced subset,
and examples of the inverted-pair obstruction and endpoint
closure. The proof above handles arbitrary orders.

    python3 -B 04-computation/experiments/chan_pak_mixed_cycle_correction.py
    python3 -OB 04-computation/experiments/chan_pak_mixed_cycle_correction.py
