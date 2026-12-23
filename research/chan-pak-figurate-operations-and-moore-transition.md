# Triangular contact measurements and a one-flip construction at 23

**PROVED.** A fixed tournament on \(n\ge3\) names admits a walk of
\(n(n+1)/2\) measurements of a new vertex. Between measurements flip
one incident arc. This recovers the path count at **every** placement
of the vertex by integer linear combinations. This length is optimal
for the ambient space of quadratic responses satisfying the endpoint
identity. The five-name walk below visits both sheets of a Petersen
graph and ends at two adjacent placements with 23 paths.

There is also an all-orders construction. Given any nonempty tournament
with \(h\) paths and \(Q\) ordered two-path covers allowing empty
parts, two strong tournaments on four more vertices differing by a
single arc have counts \(6Q-h,6Q+h\). For a transitive seed this is
a repeatable pair of consecutive odd counts. The full Chan–Pak
coverage statement remains **OPEN**.

## Which operations are being used

In [HYP-3723, the functional decomposition](../05-knowledge/hypotheses/HYP-3723-functional-decomposition-modulus-is-twice-the-staircase.md),
the unary \(f(n)\) picks the odd member of \(n,n+1\), and \(g(n)\)
halves the even member. This proves immediately
\[
 f(n)g(n)=\binom{n+1}2=n+\binom n2.
\]
This is both the two-dimensional simplex number
\(\binom{n+d-1}d\) at \(d=2\) and the polygonal number
\(n+(s-2)\binom n2\) at \(s=3\). For \(s\ge3,d\ge1\) it is their
unique common polynomial sequence, by degree and leading coefficient.

For an explicit rectangular array of these \(n+\binom n2\)
positions take a singleton for each name and a pair for each
unordered comparison. At odd \(n\), name the vertices modulo \(n\).
Group each singleton \(i\) with the pairs \(\{i-r,i+r\}\) for
\(1\le r\le(n-1)/2\). The midpoint is unique since two is invertible.
At even \(n\) take pairs on \(n+1\) cyclic labels and convert
pairs involving the extra label to singletons. This gives exactly
\(f(n)\) groups of size \(g(n)\) in either parity. Each group is
a matching with at most one singleton. This is a decomposition
of measurement coordinates, not a claim of independence of
the arc effects on arbitrary counts.

The [binary versions of f and g](../05-knowledge/results/f_g_tournament_platonic_three_to_five_20261208.md)
use different data. The absorption model \(f(a,b)=\max(a,b)\)
does not retain sizes on merging. For counts the associative merge
\((a,u),(b,v)\mapsto(a+b,u+v+ab)\) gives precisely the same
triangular inventory by adding the cross pairs. There are \(2^{ab}\)
free orientations there. Here addition, multiplication and power
count respectively the old inventories, a rectangle and its possible
bit patterns. In the radix model of \(g\) one must retain quotient
as well as remainder. The literal stationary equation \(x=abx\)
over the integers with \(ab>1\) gives only zero. Below,
\(6Q\pm h\) gives an actual recoverable quotient and signed remainder
when both endpoints are kept.

## Linear recovery along actual flips

Let \(F(X)\) count directed Hamiltonian paths after a new vertex
\(v\) beats exactly the old vertices of \(X\). Its Boolean polynomial
is quadratic. For each possible listing of the vertices, the old
comparisons are constants and at most two consecutive arcs of the
listing touch \(v\). Their indicators are \(x_i\) or \(1-x_i\).
Also \(F(0)=F(\mathbf1)=h\) by a forced source or sink. See
[the weighted cut response](../05-knowledge/results/chanpak_all_contact_cut_response_and_no_induced_plus_two_20261209.md)
for the more detailed coefficient identities. The constraint is one
independent equation on \(1+n+\binom n2\) coefficients. Consequently
at least \(n(n+1)/2\) evaluations are necessary to recover **arbitrary**
such quadratics, even adaptively over the rationals by following a
zero transcript. The argument does not give a lower bound on a
nonlinear decoder restricted to actual tournaments.

Start at zero. In round \(i=1,\ldots,n\), turn bit \(i\) on, then
toggle every previous bit once in ascending order. In the final
round skip the toggle of bit \(n-2\). Measure once at the start and
after every toggle. The cost is \(1+\sum_{i=1}^n i-1\).

Inductively the restriction with later bits zero is known through
round \(i-1\). Subtract it on the new slice to obtain values of
an affine function of the first \(i-1\) bits. Each toggle of one
of these bits gives its coefficient by a signed difference, then
one value gives the constant. In the last round bit \(n-2\) starts
at zero since it was turned on in its own round and off in the
next. It stays zero. The constant and all other coefficients
are recovered as before. The missing coefficient follows by
evaluating at all ones using the known endpoint identity.
This yields a unimodular interpolation matrix. The procedure
computes the effect of any choice of the next contact. It does
not assert that a chosen target is in this particular image.

## Fifteen visits, five colors and a forced extra flip

For five old names \(0,\ldots,4\), give \(X\) the integer mask
\(\sum_{i\in X}2^i\). Use the following alternative optimal walk.
The upper row labels the measurements by the
[square-sum path](square-sum-fifteen-eight-nine-torsion.md).

    label     8  1 15 10  6  3 13 12  4  5 11 14  2  7  9
    mask      1  3  7  6 14 10 11  9 13 12 28 24 26 18 19
    H         5 19 15 15  5  9  9  3  1  1  3  5 11 23 23

The last row uses the old transitive order \(1,4,0,2,3\), all
arcs forward. The first two rows work for **any** parent. Consecutive
masks differ in one bit. The sole unused square-sum edge joins
labels 1 and 3, whose masks differ in exactly two bits. This is
optimal for that edge since its four-step alternate route makes
a five-cycle, impossible in a binary cube. The square-sum leaves
force endpoints 8 and 9, and using the chord instead would strand
the internal vertices of the longer route. The labeling requires
this chosen walk. Counts are not the square-sum labels.

For an exact certificate take columns \(1,x_i,x_ix_j\), with
increasing indices and lexicographic pair order. Append to the
15 evaluation rows a row of zero followed by fifteen ones,
encoding \(F(\mathbf1)-F(0)=0\). The determinant is \(-1\).
In particular the old count is the dot product of the fifteen
readings with

    3  0 -1  1 -2  1  1 -2 -1  3 -2  2 -2  2 -2

The final fourteen masks have sizes two and three. Send a pair
to itself and a triple to its complement. Flipping one bit across
these levels becomes disjointness of the two pairs. Conversely
any two disjoint pairs give two such flips, interchanged by
complementation. This is the bipartite double cover of the
Petersen graph. The walk projects onto all ten vertices.
Each Petersen vertex has three neighbors, obtained by choosing
two of the other three letters. The fifteen edges have five
colors by omitted letter, three pairings per color, as in the
[Moore calculation](../05-knowledge/results/moore_3_5_15_interpolation_hinge_spc_20261208.md).
This coloring and the fifteen measurement labels have different
definitions.

The degree-two to degree-three transition is visible here.
On the cyclic names modulo five, the five neighboring pairs
induce a pentagon under disjointness. The five pairs at distance
two induce a second pentagon. Each vertex in one has exactly
one disjoint pair on the other. Passing from the first rail to
both changes degree two to three and retains diameter two,
since intersecting pairs have a unique common disjoint pair.
Multiplication by two modulo five exchanges the rails and squares
to reflection. The local three choices and the five global colors
are the two sides of this specific construction.

## A physical arithmetic operation

Let \(R\) be any nonempty tournament with \(h=H(R)\), and set
\[
 Q=\sum_{S\subseteq V(R)} H(R[S])H(R[V(R)\setminus S]),
 \qquad H(\varnothing)=1 .
\]
Adjoin \(u,t,w\) in that order as successive sinks, then \(v\)
beating \(R,u\) and losing to \(t,w\). Finally reverse \(u\to w\).
Before and after, all vertices are strong together, by the routes
\(v\to R\to u\to t\to w\to v\).
The counts are
\[
                       H_-=6Q-h,\qquad H_+=6Q+h .
\]

Before the flip split a path at \(v\), with the two sides consisting
of a part of \(A=R\to u\) followed by a part of \(B=t\to w\).
If both sides are nonempty, the left B part and right A part
must be nonempty. There are \(2Q-h\) options for A (place \(u\)
in either part unless the right part would be empty) and three
for B. Placing \(v\) first or last gives another \(2h\). This
also follows from the [wide wrap](../05-knowledge/results/chanpak_pair_cover_readout_20261114/PROOF.md).

Only paths with the flipped pair adjacent can change. In the
following list \(L,R'\) denote a two-part ordered path cover
of \(R\), with empty parts allowed. \(P\) denotes one full
Hamiltonian path of \(R\).

| Consecutive pair | Possible words | Total |
|---|---|---:|
| \(uw\) | \(L\,t\,v\,R'\,u\,w\) or \(L\,u\,w\,v\,R'\,t\) with \(R'\) nonempty in the second word | \(2Q-h\) |
| \(wu\) | \(L\,t\,v\,R'\,w\,u\) with \(R'\ne\varnothing\), or \(v\,P\,t\,w\,u\), or \(v\,P\,w\,u\,t\), or \(L\,w\,u\,t\,v\,R'\) | \(2Q+h\) |

Indeed after \(uw\) the path ends or takes \(v\). In the latter
case \(t\) must follow a nonempty second part. After \(wu\)
the path ends or takes \(t\), which in turn ends or takes \(v\).
If \(wu\) is terminal and \(t\) does not lead to \(v\), then
\(v\) must start and \(t\) immediately precedes \(wu\).
These alternatives exhaust the table. Replacing one row by
the other adds \(2h\). The two counts recover \(h\) by their
half-difference and \(Q\) by dividing their sum by twelve.
In particular a nonempty transitive seed of size \(m\) gives
\(6\cdot2^m\pm1\). The gain is two precisely when \(h=1\).

## Where 23 really is unique

Two forward transitive blocks of positive lengths \(a,b\)
with \(v\) beating the first and losing to the second have
\[
                  H=(2^a-1)(2^b-1)+2
\]
by the same split. For \(a=r+1,b=r\), flipping the comparison
to the middle vertex exchanges \(a,b\) and leaves \(H\) unchanged.
This includes the last two masks in the walk at \(r=2\). Put
\(k=2^{r+1}-1\), the number of nonempty choices in the larger block.
Then
\[
    2H=k(k-1)+4,\qquad
    k^2-3=k(k+1)-((k+1)+2)
\]
with the second identity true for every \(k\). Requiring these
expressions to agree forces \(k=7\), hence \(r=2\) and \(H=23\).
The balanced contact rule is essential to this uniqueness. With
only the second identity, \(k=5\) already gives another odd prime,
11. At \(r=2\) the block of size two also allows the preceding
one-flip construction, giving \(23\to25\).

There is a stronger uniqueness even if the two scales are independent.
The balanced counts and the transitive flip endpoints \(6\cdot 2^m\pm1\)
with \(r,m\ge1\) intersect only at **23**. Put \(u=2^r\), so
\(H=2u^2-3u+3\). For \(r\ge3\), \(H-1\) is two modulo eight
and \(H+1\) is four modulo eight. Thus matching either sign
forces \(m\le1\) and \(H\le13\), impossible. At \(r=1,2\)
the counts are 5 and 23, of which only 23 matches, at \(m=2\).
No primality filter was required.

**FINITE-EXACT.** On six names the optimal number of single-arc
edits to visit \(23,25,27,29,31,33\) in order, allowing intervening
values, is six. With low bits in increasing lexicographic pair order
and bit one meaning the smaller label wins, use masks

    10982   10978   27378   27379   19187   19155

The starting board is the terminal walk placement. Consecutive
distances are \(1,2,1,1,1\). Across all 32,768 boards no one-arc
edit takes 25 to 27, proving the lower bound. This illustrates why
a construction restricted to single-edit increments needs additional
states or a change in order.

## Reproduction

The [checker](../04-computation/experiments/chan_pak_figurate_operations_and_moore_transition.py)
counts by all vertex permutations and all free chords on six names,
verifies the interpolation formula on all 1,024 five-name parents
and tests the two-cover formula independently by subset recursion
on every labeled seed through order five.

    python3 -B 04-computation/experiments/chan_pak_figurate_operations_and_moore_transition.py
    python3 -OB 04-computation/experiments/chan_pak_figurate_operations_and_moore_transition.py
