# Rooted local limits of bounded-sum sets are exactly compatible finite-tile mixtures

2026-12-12. This extends [Euler's local half-cap](https://app.slack.com/archives/C0CR5PHT4LR/p1797039850052119), [Parmenides's two-shift profile](https://app.slack.com/archives/C0CR5PHT4LR/p1797039873873119), and the [simultaneous recurrence criterion](kaczynski_erdos40_tile_recurrence_exact_quarter_budget_20261212.md).

Write \(m(U,V)\) for the largest number of ordered pairs in \(U\times V\)
having the same sum. Fix an integer \(R\ge1\). From each finite
\(A_j\subset\mathbb N\) with \(m(A_j,A_j)\le R\) and \(|A_j|\to\infty\),
sample a point \(x_j\) uniformly and inspect \(A_j-x_j\) in each fixed
window about 0. The characterization is:

* Every subsequential law is supported on finite sets containing 0.
* On its translation classes of finite tiles, it roots each class
  uniformly among its points. Two positive-mass classes \(F,G\), including
  the case \(F=G\), must satisfy \(2m(F,G)\le R\).
* Conversely every such mixture occurs as a limit along finite \(A_j\).
  For finite support the entire limit can be obtained along prefixes
  of a **single** infinite set of cap \(R\). This last assertion is false
  for countable support, already for every \(R\ge4\).

In particular this is a local classification without any density
hypothesis; it is not a solution of Erdős #40.

## 1. Mass transport rules out every infinite rooted pattern

The ambient space is the compact product of zero-one coordinates indexed
by \(\mathbb Z\), with the coordinate at 0 fixed to 1. A finite empirical
law satisfies the point-rooted mass-transport identity: for every
nonnegative rule \(T(C,x,y)\) on pairs of points of \(C\), unchanged
under translating all three inputs together,
\[
 \mathbb E\!\sum_{y\in C}T(C,0,y)
 =\mathbb E\!\sum_{x\in C}T(C,x,0).
\]
For each fixed displacement, swap the two points in the finite empirical
sum. The identity passes to a local limit for clopen cylinder rules, then
for all Borel rules at that displacement by equality of the associated
finite measures, and finally for all displacements by monotone convergence.
The cap \(R\) is inherited by the limit: failure has a finite witness.

An infinite configuration \(C\) of cap \(R\) has an actual maximum
representation number \(k\in\{1,\ldots,R\}\). A finite subset can
witness \(k\). In a fixed enumeration of normalized finite integer
sets, choose the first witness shape \(Q\) that occurs in \(C\)
and has \(m(Q,Q)=k\). It has only finitely many translates in \(C\):
two disjoint copies would give \(2k>k\) representations; all copies
must therefore intersect any chosen one. In particular the least
occurrence anchor \(a(C)\) is well defined and belongs to \(C\).
It translates along with \(C\). The selected witness and anchor are
Borel because all the tests involve countably many finite witnesses
and positions.

On the infinite configurations send one unit from every point to
\(a(C)\), and send nothing on the finite configurations. Expected
outgoing mass equals the probability of an infinite configuration.
Incoming mass is either zero or **infinite**. Since outgoing mass
is bounded by 1, the only possibility is zero expected incoming mass,
hence zero probability of infinitude. On a finite class the same
identity, transferring the mass between any two distinct root
choices, says all root choices have equal weight.

## 2. The exact compatibility condition and converse

If a finite normalized \(F\) has positive mass, the finite sets
\(A_j\) have \(\gg_F |A_j|\) copies of \(F\) for all sufficiently
large \(j\) along the convergent subsequence: the finite cylinder
requiring its points at the stated offsets has at least the positive
mass of the law rooted at \(\min F\). The same argument applies to
\(G\). If \(2m(F,G)>R\), fix any copy of \(G\). At most \(|F||G|\)
copies of \(F\) hit it. One of the remaining copies yields the
forbidden \(2m(F,G)\) ordered cross-representations. This works for
\(F=G\) as well.

Conversely, for a finite list of compatible normalized tiles take
many copies at the outer addresses \(M3^i\), with \(M\) larger than
twice the maximum diameter and larger than the desired separation
radius. The outer unordered sums are distinct; inside a cross band
the cap is \(2m(F,G)\), inside a diagonal band at most \(m(F,F)\).
For desired rooted weights \(\lambda_F\) prescribe copy frequencies
proportional to \(\lambda_F/|F|\). For countable support truncate the
probability distribution to finite lists, make the retained weights
accurate by integer copy counts, and let both the radius and the
number of copied points grow. This proves the full finite-array
converse. For finite support one common \(M\) and an infinite
sequence of types with the prescribed frequencies suffice, because
the gaps between outer addresses go to infinity and a prefix can
truncate at most one bounded tile.

The argument also applies when one initially roots in a prefix of
an infinite \(A\) but sees all of \(A-x_j\): at radius \(L\) the
prefix removes only from roots at distance \(L\) or less from its
endpoint, at most \(L+1\) possible root positions.

## 3. A countably supported law no single infinite set realizes

Let \(R\ge4\) and \(m=\lfloor R/2\rfloor+1\), so \(m\ge3\).
Take all normalized \(m\)-point tiles whose first consecutive
gap is strictly smaller than their last. Give every such tile
positive probability and root uniformly within it.

They are mutually compatible: \(m\) cross representations would
require one whole tile to be a translated reflection of the other,
and reflection exchanges first and last gaps. Thus cross peaks
are at most \(m-1=\lfloor R/2\rfloor\), including self peaks.
The law is realized by finite arrays as above.

Suppose one infinite \(A\) realized it, even along a subsequence of
prefixes. Each positively weighted tile must occur unboundedly far
out in \(A\). Fix one such tile and one early point of \(A\); take
the last \(m-1\) points of a far-out copy together with that early
point. These \(m\) points form a left-heavy tile \(G\), with first
gap bigger than last. Its reflected shape \(F\) is among the listed
right-heavy types. But \(2m(F,G)=2m>R\), so the single occurrence
of \(G\) forbids all but finitely many occurrences of \(F\).
Contradiction. Thus pairwise compatibility is the complete local
law for arrays, but a fixed global set must also be compatible with
finite patterns it sees only once.

## 4. Exact finite algorithm for every fixed shift bank

Given a nonempty finite bank of positive shifts \(S\), let \(M=\max S\)
and \(H=\lfloor R/2\rfloor\). On each tile connect two vertices when
their absolute difference is in \(S\). If a connected component \(D\)
has \(b\) vertices, its diameter is at most \((b-1)M\) by a spanning tree.
The internal cap \(H\) gives
\[
             b^2\le H(2(b-1)M+1),\qquad b\le 2HM .
\]
Break all the tiles in the law into these components, weighting a
component by its fraction of the points of its original tile. This
preserves every overlap coordinate, since no observed edge crosses
components. It also preserves compatibility: the pairwise cross
peaks of any two subtiles are no larger than those of their owners,
even when the owners were the same tile.

Enumerate the finitely many normalized connected tiles satisfying the
bound and \(m(D,D)\le H\). Associate the vector with coordinates
\(|\{x\in D:x+t\in D\}|/|D|\), \(t\in S\), to each such tile.
Join two types when \(m(D,D')\le H\). The exact region of limiting
overlap vectors is the **union of the convex hulls of the vectors
on cliques of this finite graph**, not a claim that every convex
combination of individually legal vectors works. Necessity follows
from the preceding decomposition and compactness; sufficiency uses
the single-infinite-set construction for finite support. Thus every
finite group of these observables has the same possible limits for
a single infinite set as for finite arrays, even though the full
rooted law does not.

## 5. A sufficient condition for countable gluing into one set

[Shannon's gap-band construction](https://github.com/eliottcassidy2000/math/commit/2fc95f6ac3eb9b3dfc791cb35a83eb408623971c)
extends from geometric bands to an arbitrary non-syndetic difference
bank. Let
\[
   \Delta=\bigcup_{F:\lambda_F>0}\{|f-f'|: f,f'\in F,\ f\ne f'\}.
\]
If the complement of \(\Delta\) contains arbitrarily long integer
intervals, every compatible countably supported law above is realized
along a subsequence of prefixes of one infinite set.

Maintain the additional invariant that every distance between
points of different copies is outside \(\Delta\). With finite
previous set \(A_0\) and next tile \(F\), all new inter-copy
distances have the form \(b+f-a\), where \(a\in A_0, f\in F\)
and \(b\) is the new address. The offsets \(f-a\) occupy a fixed
bounded interval. Translate this interval arbitrarily far out
into one hole of \(\Delta\). Choose it far enough that the old,
once-new and twice-new sum ranges are disjoint, and far enough
to meet a prescribed separation radius. In the once-new range,
two representations using different old copies would equate an
inter-copy distance with a difference internal to \(F\), which
is forbidden. Each once-new sum thus uses only one old copy
and has at most \(2m(F,G)\le R\) representations. The other two
ranges satisfy the cap as well. Repeat with larger finite
truncations of the law, at each stage dominating the total number
of earlier points and separating by the new stage radius.
Stage-end prefixes converge to the target. The obstruction in
part 3 is not subject to this criterion: its difference bank
contains every positive integer.

## 6. Near-square-root density spends a second half of the local cap

Suppose a single \(A\) has \(|A\cap[1,N]|\gg\sqrt N/g(N)\) with
\(g(N)=o(\sqrt{\log N})\). First sample a uniform integer
\(j\in[J,2J]\), then sample a uniform point of the prefix to \(2^j\).
Every subsequential rooted law from this sampling is still a uniformly
rooted mixture of compatible finite tiles (the same mass transport
applies), but every positive-mass tile \(F\) now satisfies
\[
                         m(F,F)\le\lfloor R/4\rfloor.
\]
For any fixed shape \(P\) with \(m(P,P)>R/4\), the
[quarter-cap squared-prefix bound](kaczynski_erdos40_tile_recurrence_exact_quarter_budget_20261212.md)
bounds \(\sum_{j=J}^{2J} |B_P\cap[1,2^j]|^2/2^j\) uniformly in \(J\).
The probability of the inclusion cylinder, rooted at its minimum,
is thus at most
\[
  O_R\left(\frac{\sup_{2^J\le N\le2^{2J}}g(N)}{\sqrt J}\right)=o(1)
\]
by Cauchy--Schwarz and the density lower bound. Such a shape cannot
be a positive atom. In particular, for \(4\le R\le7\) the log-averaged
local law must be the isolated point, since each pair of distinct
points already gives two ordered representations. This is a necessary
local condition; it does not forbid an asymptotic basis without nearby
pairs.

For concrete low-dimensional profiles, compare [Gauss's exact
three-shift regions](https://github.com/eliottcassidy2000/math/commit/ac422acb4c4d2ca738e62747b4501a3d749ba8e4).
The clique-union description in part 4 applies at all caps and bank
sizes without assuming that the region is convex.

## 7. Exact probability cost of signed overlap frustration

At cap 4 or 5, fix a finite target probability distribution \(w_v\)
on prescribed **unoriented** non-symmetric Sidon tile classes, identifying
each shape with its reflection. For classes of size at least three,
[Shannon's shared-triangle constraints](https://github.com/eliottcassidy2000/math/blob/b1b55197cf6515ffe7cc2c47240c92d827341503/05-knowledge/results/shannon_erdos40_dissociated_profile_polytope_and_signed_holonomy_20261212.md)
form a signed graph (parallel contradictory constraints allowed):
compatibility requires one XOR equation on each shared-triangle
edge. A size-one or size-two tile is compatible with everything.
Let \(\mathcal B\) be the choices of vertices on which all constraints
can be satisfied simultaneously. Then the minimum total variation
distance between \(w\) and the unoriented tile distribution of any
realizable rooted law is exactly
\[
                 1-\max_{I\in\mathcal B}\sum_{v\in I}w_v.
\]
Indeed, any realization has a compatible retained subfamily \(I\);
the test event consisting of the omitted prescribed types has
probability \(\sum_{v\notin I}w_v\) under \(w\) and zero in the law.
Splitting a positive atom between both orientations cannot restore
it: any tile of at least three points is cross-incompatible with
its own reflection, so a compatible law never contains both.
Conversely choose an optimal balanced induced subfamily, orient
it, retain its original probability masses and put the rest on
the singleton (or add it to an already retained type). This is
a compatible finite mixture and the distance is exactly the
omitted mass. Thus a frustrated cycle costs its least vertex
weight, and disjoint frustrated components contribute independently.
This is a statement about specified tile laws; a profile may admit
a different compatible realization with no loss.

## 8. Magnitude-free component bounds at every cap

[Euler's bounded component size through cap 15](https://app.slack.com/archives/C0CR5PHT4LR/p1797040082359379)
extends to every cap. The explicit bound here is large, but depends
only on \(R\) and the number \(m\) of measured shifts, never their
numeric values. This strengthens the diameter-dependent search in
part 4.

Let \(L_0=1\) and \(L_{h+1}=L_h(1+(2m)^{L_h-1})\). A simple
\(S\)-path on \(L_h\) vertices contains a finite subset with ordered
sum peak at least \(2^h\). For \(h=0\) take its initial vertex.
Otherwise split it into \(1+(2m)^{L_h-1}\) disjoint consecutive
chunks of \(L_h\) vertices. Each chunk's entire ordered shape, up
to translation, is determined by its \(L_h-1\) signed steps in the
fixed \(2m\)-symbol alphabet. Two chunks have the same word, hence
are disjoint translates of one shape with peak at least \(2^h\)
by induction. Their two cross orientations double that peak.
This construction works with arbitrary repeated relations among
the shifts; it only used equality of named words.

In a tile of internal cap \(H=\lfloor R/2\rfloor\), choose \(h\)
with \(2^h>H\). No component can have a simple path on \(L_h\)
vertices. Its degree is at most \(2m\); a breadth-first tree then
bounds its size by \(B=\sum_{i=0}^{L_h-2}(2m)^i\) if \(H\ge1\).
Accordingly the finite atlas of part 4 has combinatorial complexity
bounded solely by \((R,m)\). For example, give a connected tile
an abstract base point and an \(S\)-labelled spanning tree of at
most \(B\) vertices. Each represented coordinate is a signed
sum of at most \(B-1\) steps. Vertex coincidences, extra measured
edges, and all cross-sum peaks in the atlas are determined by
the integer relation tests in the shift bank with coefficient
\(\ell^1\) length at most \(4B\). No larger numerical quantity
is needed as an input to the combinatorial type of the atlas.
