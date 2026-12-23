# Intersecting triangle cores and the cost of the ternary companion

**PROVED with a finite-exact core classification.** Let
\(I_T(t)=\sum_k\alpha_k t^k\) enumerate unordered packings of
vertex-disjoint directed odd cycles of lengths at least three,
with cycles taken up to cyclic rotation and \(\alpha_0=1\).
Write \(H=I_T(2)\) for the ordinary number of Hamiltonian paths,
\(H_3=I_T(3)\), and
\[
                    D=H_3-(3H-1)/2.
\]
The [packing identity and regular five obstruction](tournament-five-chan-pak-packing-defect.md)
and the [two ladder coordinates](littlewood-seven-ternary-ladder-square-sum-and-chanpak.md)
give the starting point. The ordinary count loses the packing
information. Here we characterize the entire lower boundary \(D=0\)
and bound how many targets a thin neighborhood of it can cover.

1. Up to transitive padding, the tournaments with \(D=0\) are
   one-apex tournaments and three explicit families based on
   five vertices. The additional families have counts \(15\),
   \(18\cdot2^r-3\), and \(12\cdot2^r+1\), \(r\ge0\).
2. On \(H=7\cdot3^j\) only the one-apex case is possible at
   \(D=0\). The simultaneous rungs through \(j=24\) occur
   **exactly** at \(2,8,9,12,13,14,16,17,19\).
3. For every fixed \(0<\epsilon<1/7\), the number of distinct
   positive odd targets \(H\le X\) admitting **any** tournament
   with \(D\le X^{1/7-\epsilon}\) is at most
   \[
                       (\log_e 2)X/2+o(X).
   \]
   Thus an asymptotic lower proportion \(1-\log_e 2\) of the
   odd targets requires larger defect in every realization.
   This is a restriction on constructions. Whether every positive
   odd number other than 7 and 21 occurs is **OPEN** here.

## Three seeds suffice

The exact expansion
\[
 D=\sum_{k\ge2}(3^k-3\cdot 2^{k-1})\alpha_k
\]
shows that \(D=0\) is equivalent to having no two disjoint directed
triangles. Indeed every directed cycle in a tournament contains
a directed triangle on its vertex set, by shortening along chords.
If some vertex meets every triangle, deleting it leaves a transitive
tournament. This is the one-apex case, including transitive boards.

Suppose instead that the triangles intersect pairwise and have
empty total intersection. Two triangles must meet in a single
point. Otherwise two distinct triples have a common pair \(a,b\)
and remaining points \(c,d\). A third triple avoiding \(a\) must
be \(b,c,d\) and one avoiding \(b\) must be \(a,c,d\).
All four triples on four points cannot be directed triangles,
as a vertex beats at least two others somewhere on that board.
Now take a pair meeting in a single point and another triangle
avoiding it. Their union has at most six vertices since the third
meets each of the first two. These three already have empty
intersection.

Enumerate the \(2^{10}\) and \(2^{15}\) labeled boards of orders
five and six. Retain pairwise intersection with empty total
intersection and reject if any vertex deletion still has that
property. Quotient by every permutation. There is no minimal
six and there are exactly three fives. Here and below bit \(i\)
of an outgoing mask denotes a win against vertex \(i\), from
zero. An exterior word lists masks of wins against the seed,
in forward transitive order, with arbitrary repetitions and
omissions allowed.

| Seed | Outgoing masks | Allowed mixed exterior word |
|---|---|---|
| B | \(14,20,24,18,1\) | \(15,14\) or \(17,1\) |
| E | \(12,21,24,18,1\) | \(23,21,17,1\) |
| R | \(6,12,24,17,3\) | empty |

To verify the last column, every triangle must use at least
two vertices of the seed. With only one seed vertex it would
miss some triangle in the seed. Hence the exterior is transitive
and, for each seed vertex, the exterior wins form an initial
segment. The masks are decreasing by inclusion. Check each of
the thirty mixed masks individually and each ordered pair of
survivors, adjoining the first before the second. The allowed
pairs are precisely the equal pairs and ordered two-element
subsequences of the displayed words. These conditions are also
sufficient. A triangle involves at most one exterior vertex, so
two disjoint triangles would be detected by the two-mask test.
The all-ones and all-zeros masks give only transitive padding
before and after. The seed remains present, so no common vertex
can arise.

### Why the resulting numbers are dyadic

For B the first word enlarges vertex zero to a transitive
block, placing 15 before zero and 14 after. The second enlarges
vertex four, placing 17 before and 1 after. For E the first
two masks similarly enlarge vertex one and the last two enlarge
vertex four. These are modules, with identical comparisons to
all other vertices. Write \(r\) for the total number of added
mixed vertices.

In a directed cycle each enlarged block occurs in at most one
cyclic run. Otherwise two intervening nonempty stretches outside
the block can each be closed using a different vertex of the
block. Each stretch has at least two vertices since the block
is a module. That would give two disjoint cycles. Consequently
cycles are obtained from seed cycles by substituting a nonempty
increasing subset for each visited enlarged vertex. In a block
of size \(1+s\) there are \(2^s\) odd and \(2^s-1\) positive
even choices. Counting odd cycles thus makes \(H=1+2\alpha_1\)
affine separately in each variable \(2^s\). Evaluating at zero
and one **added vertex** per block determines this polynomial.

| Seed | No addition | One to either allowed block | One to each simultaneously | \(H\) |
|---|---:|---:|---:|---:|
| B | 15 | 33 | forbidden | \(18\cdot2^r-3\) |
| E | 13 | 25 | 49 | \(12\cdot2^r+1\) |
| R | 15 | forbidden | forbidden | \(15\) |

These small evaluations follow from the direct subset path
recursion in the checker. On the \(7\cdot3^j\) ladder, B has
valuation exactly one at three and never gives 21, E has valuation
zero and never gives 7, and R has the wrong count. This proves
the claimed reduction at **all depths**.

## A square-root inverse and the two adjacent successes

Encode the opponents of an apex in transitive order by a word
of its wins, read most significant bit first. Delete initial zeros
and terminal ones since these are transitive padding. A nonempty
reduced word is a positive even integer \(w\). Each odd cycle
uses the apex and an inversion \(1,\ldots,0\) at distance \(d\),
with an even subset of the intermediate vertices. Its contribution
to \(H-1\) is \(2^{\max(1,d-1)}\). Thus the ordinary count \(g\)
satisfies
\[
 g(0)=1,\qquad g(2u+1)=g(u),\qquad
 g(2u)=g(u)+u+[u\text{ odd}].
\]
In particular \(1\le g(u)\le u+1\) by induction, using
\(g(u)\le u\) for odd \(u\). Complementing and reversing the
word preserves the weighted inversions.

For odd target \(h\ge3\), set \(m=\lfloor\operatorname{bitlength}(h)/2\rfloor\)
and \(N=2^m\). Write \(w=aN+b\), with the suffix \(b\) of
length \(m\), and \(c\) its reversed complement in those \(m\)
bits. Then \(N/2\le c<N\). Cutting inversions across the join gives
\[
             g(w)=ac+g(a)+g(c)-1+[a,c\text{ both odd}].
\]
Indeed a crossing pair of distances \(i,j\) from the cut, starting
at zero, contributes \(2^{i+j}\), with one extra at \(i=j=0\).
This is the same product mechanism as the
[all-companion profile](chan-pak-sevenfold-all-companion-profile-classification.md).
For completeness, when both \(a,c\) are odd the two sharper
bounds on \(g\) absorb the extra one. Therefore
\[
     ac<g(w)\le(a+1)(c+1),\qquad
     \left\lfloor\frac{h-2}{c+1}\right\rfloor
        \le a\le\left\lfloor\frac h c\right\rfloor .
\]
Test all integers in the displayed interval. Its width is
\(O(1)\) since \(N^2/2\le h<2N^2\), so precomputing \(g\) from
the recurrence gives \(O(\sqrt h)\) word operations and storage.

**FINITE-EXACT.** Here are all nonempty rows for \(0\le j\le24\).
The smallest word is in decimal. The other words are printed
by the checker.

| \(j\) | \(7\cdot3^j\) | Reduced words | Smallest |
|---:|---:|---:|---:|
|2|63|2|76|
|8|45927|2|74950|
|9|137781|2|172492|
|12|3720087|2|4712364|
|13|11160261|2|12761092|
|14|33480783|6|34622992|
|16|301327047|4|310520288|
|17|903981141|2|1167138204|
|19|8135830269|4|9771637588|

Here words count strong isomorphism types. The first and last
opponents make the reduced board strong. A second possible apex
would have to be one of those endpoints since they make a
triangle with the original apex. Every inversion would have
to use that endpoint. The word would be a single one followed
by zeros or a string of ones followed by a single zero.
Its count \(2^s+1\) cannot be divisible by seven because powers
of two modulo seven cycle through \(1,2,4\). Thus the apex is
unique and the complementary transitive order is forced.
In this census the adjacent exponents eight and nine arise
from actual simultaneous witnesses. Their coincidence with
other appearances of eight and nine supplies no implication
about the next rung.

For comparison, the ordinary counts at all \(j\ge2\) are
attainable by adjoining cyclic triangles in ordinal sum to a
63-path witness. That multiplies \(H\) by three but \(H_3\)
by four. In particular the empty row at \(j=3\) concerns
\(H_3=283\) alongside \(H=189\), while 189 alone is attained.

## How many odd targets can keep the defect small?

**Zero defect.** Use the same split with \(N\) chosen for
\(\lfloor X\rfloor\). Every positive even word is represented
once, allowing leading zeros in its suffix when \(a=0\).
For each \(c\) there are \(X/c+O(1)\) nonnegative \(a\)
giving \(g(w)\le X\), by the two-sided product bound.
Consequently the number of words is
\[
                X\sum_{N/2\le c<N}1/c+O(N)
                    =X\log_e2+O(\sqrt X).
\]
Since \(g(w)\ge w/2\) for positive even \(w\), only
\(O(\sqrt X)\) words can equal their reversed complement,
by choosing their first half. Pair all other words under this
involution. The three additional seed families contribute
\(O(\log X)\) values, giving at most \(X(\log_e2)/2+O(\sqrt X)\)
distinct targets. Further collisions are allowed.

**Positive defect.** For any directed triangle \(A\),
\[
             H(T-A)\le1+2D/3.
\]
Indeed adjoining \(A\) injects nonempty \(k\)-packings into
\((k+1)\)-packings and \(3^{k+1}-3\cdot2^k\ge(3/2)2^k\)
for \(k\ge1\). Discard singleton strong components throughout.
They have no effect on \(I_T\) or \(H\). The remaining order
\(n\le2\log_2 H\) follows by multiplication and the **CITED**
[Moon–Busch floor in THM-4744, Setting](../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md).
At orders 3, 4 and 5 the floor is \(3,5,9\), each at least
\(2^{n/2}\), and increasing order by three multiplies the floor
by five. A vertex is in a nonsingleton component exactly when
it belongs to a directed triangle. In a strong component there
must be an arc from some out-neighbor to some in-neighbor of
the vertex, since otherwise its out-neighbors cannot return.

### Three or more disjoint triangles force \(H=O((1+D)^7)\)

Let \(q\) be the maximum number of disjoint triangles, choose a
maximum family, and put \(M=1+2D/3\), \(l=\log_2 M\). Call a
vertex active in a deletion if it belongs to some remaining
triangle. Each deletion of one designated triangle leaves at
most \(2l\) active vertices. Each original vertex is active in
at least \(q-2\) deletions. Indeed a designated vertex can use
its own triangle except in its own deletion, while any other
vertex has a triangle whose other two vertices touch at most
two designated triangles. Hence
\[
             (q-2)n\le2ql.
\]
When \(q\ge6\) this gives \(n\le3l\).

When \(q\le5\), each deletion has at most \(q-1\le4\)
nontrivial strong components. By the same floor each component
of size \(s\) and count \(h\) has \(s\le3\log_5 h+O(1)\).
Thus each deletion has at most \(\gamma l+O(1)\) active
vertices, where \(\gamma=3/\log_2 5<4/3\). For \(q=4,5\)
the same double count gives \(n\le2\gamma l+O(1)\).

For \(q=3\) write \(A,B,C\) for the three triangles.
Call a vertex exclusive if it is active in just one deletion.
Such a vertex \(x\) lies outside the designated triangles.
If its only activity is after deleting \(A\), every triangle
through \(x\) must meet both \(B\) and \(C\). In particular
\(x\) compares uniformly with each of \(A,B,C\), since mixed
comparisons with a directed triangle make a triangle with two
of its vertices. Its win set among the three labels is a
nonempty proper subset, separating \(B\) and \(C\). Across
the cut from its winning labels to its losing labels there
must be some arc in that direction, and every such arc must
join \(B\) and \(C\), since it closes a triangle through \(x\).
Thus the win set determines the exclusive deletion.

Win sets of exclusive vertices are nested. If \(x\to y\)
then any designated label beaten by \(y\) and beating \(x\)
would give a forbidden triangle involving both \(x,y\).
There are at most two distinct sets in this chain, hence at
most two exclusive groups. Each group with a given win set
is transitive and has a common closing arc as above. For
a group of size \(s\), every odd subset of it together with
this arc supplies a different odd cycle in its active deletion.
Thus \(1+2^s\le M\) and the total number of exclusive vertices
is at most \(2l\). All others are counted at least twice, giving
\[
                2n-2l\le3\gamma l+O(1),
                \qquad n\le3l+O(1).
\]

Finally delete one designated triangle \(A\) from any Hamilton
path, retaining the permutation of its three vertices and the
four possibly empty path segments. There are at most \(4^{n-3}\)
allocations of remaining vertices to segments. For each allocation
the product of the four path counts is at most \(H(T-A)\), since
their disjoint cycle packings combine injectively. Consequently
\[
              H\le 6\cdot4^{n-3} H(T-A)=O(M^7).
\]

### Exactly two disjoint triangles

In the remaining positive case fix two disjoint triangles
\(A,B\). The exterior is transitive. Each of the six incidences
with it is a one-apex word of count at most \(1+2D/3\), by
deleting the opposite triangle and restricting to the one-apex
subboard. Restriction cannot increase the packing sum.
For \(D\le L\) each reduced word therefore has \(O(1+L)\)
choices by \(g(w)\ge w/2\). At a given exterior length there
are \(O(\log X)\) ways to restore padding, including the purely
monotone case. There are \(O(\log X)\) choices of that length,
and a bounded number of orientations on the six anchors. This
gives at most \(O((1+L)^6\log^7 X)\) counts. Together the two
positive cases give
\[
           O\big((1+L)^{7}+(1+L)^6\log^7 X\big).
\]
Putting \(L=X^{1/7-\epsilon}\) proves the asserted estimate.
At \(L=X^{1/8}\), the number of positive-defect targets is
\(O(X^{7/8})\), with no conjecture about a multiplication table
or an arithmetic orbit required.
Counting distinct target integers here avoids any assumption
about how many tournaments of a given count are isomorphic.

## Reproduction

The [checker](../04-computation/experiments/chan_pak_intersecting_triangle_cores.py)
enumerates the two seed universes, the masks and all allowed
chains through four extra mixed vertices. It compares the word
formulas with direct subset recursion through nine bits and the
inverse with a direct scan for all odd targets from 3 through
1999. To check the exclusive groups, take three triangles oriented
\(A\to B\to C\to A\), with a vertex \(y\) beating \(A,B\)
and a vertex \(x\) beating just \(A\) among these groups.
Taking \(y\to x\) realizes both exclusive groups, while reversing
it makes both vertices active twice. The complete ladder search ends at \(7\cdot3^{24}\).
The asymptotic assertions use the proofs above.

    python3 -B 04-computation/experiments/chan_pak_intersecting_triangle_cores.py
    python3 -OB 04-computation/experiments/chan_pak_intersecting_triangle_cores.py
