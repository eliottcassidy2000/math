# Five diameter paths recover a tournament on the self-dual 125 chart

**PROVED with finite-exact minima.** Put \(G=G(125,57)\).
Choose any tournament on five names, identify its names with the residues
modulo five, and lift its directions periodically to the horizontal edges
of \(G\). A query takes a shortest path of length twelve, the diameter,
and returns **one integer**, the number of horizontal steps going with
their arrows minus the number going against. Spokes contribute zero.
Either direction of travel is allowed, independently of the arrows.

The sharp worst-case numbers of queries are

| Paths available | Recover the tournament on the given labels | Identify its isomorphism class |
|---|---:|---:|
| Chosen in advance, all from one vertex | 5 | 5 |
| Chosen in advance, arbitrary starts | 5 | 5 |
| Adaptive, all from one vertex | 5 | 5 |
| Adaptive, arbitrary starts | 4 | 4 |

These are counts for exact integer responses, with no errors and a known
chart. The graph itself stays undirected for distance calculations. Its
diameter does not distinguish orientations. This result uses the
**paths realizing the diameter** and the directions encountered on them.

## How the five names enter

Use vertices \(O_i,I_i\) for \(i\bmod125\), horizontal steps one on
the outer shore and 57 on the inner, and spokes \(O_iI_i\).
Reduction modulo five gives \(G(5,2)\), the ordinary Petersen graph.
Contracting its five spokes gives \(K_5\). The pentagon and pentagram
supply complementary sets of five comparisons, since \(57=2\bmod5\).
The ten signs in a tournament are therefore exactly a periodic choice of
directions on the horizontal edges. No tie or distance comparison is
used to manufacture the directions. There are \(2^{10}\) labeled inputs,
52 types under symmetries of this chart, and 12 up to arbitrary
permutation of the five names. See the [orbit census](tournament-five-petersen-circulation.md).

The [Gaussian diameter proof](shannon-125-self-dual-petersen-lee-diameter-12.md)
uses the square lattice with basis \((11,2),(-2,11)\). Rounding
the corner \((6.5,-4.5)\) inward gives \((6,-4)\) of minimum Lee
length ten in its residue. Its class is \(6-4\cdot57=28\bmod125\).
The quarter-turn \((x,y)\mapsto(-y,x)\) acts by 57, producing
the other three vectors in its orbit. Each of their classes has
outer cyclic distance 28 or 29, so a shortest outer-to-outer path
uses two spokes and ten horizontal steps. The inner version follows
by the shore exchange \(O_i\mapsto I_{57i}\) and
\(I_i\mapsto O_{57i}\). Its square negates the index.

## An explicit optimal fixed choice

Write \(W_i(x,y,j)\) for the following path from \(O_i\). Take \(j\)
outer steps in the sign of \(x\), cross a spoke, take \(|y|\) inner
steps in the sign of \(y\), cross back, then finish the remaining
\(|x|-j\) outer steps in the sign of \(x\). Use these five paths.

| \(i\) | \(x\) | \(y\) | \(j\) | End index |
|---:|---:|---:|---:|---:|
|0|−6|4|2|97|
|0|−4|−6|1|29|
|0|−4|−6|4|29|
|0|4|6|1|96|
|0|6|−4|3|28|

In lexicographic pair order \(01,02,03,04,12,13,14,23,24,34\), use
\(v_{ij}=1\) when \(i\) beats \(j\), otherwise \(-1\). The response
vector is \(Mv\) with
\[
 M=\begin{pmatrix}
 -1&1&-1&2&0&0&-1&-1&1&-2\\
 -1&-1&1&2&-1&-1&1&0&-2&0\\
 0&-1&1&1&-1&-1&2&-1&-1&-1\\
 2&1&-1&-1&0&2&-1&0&1&1\\
 2&-1&0&0&2&-1&1&2&-1&0
 \end{pmatrix}.
\]
**FINITE-EXACT.** The \(1,024\) images are distinct. For decoding,
evaluate on the \(1,024\) sign vectors and look up the response.
For the unlabeled class use the least bit word over its 120
relabelings, with minus encoded as zero. It is the representative in
the [twelve-row table](tournament-five-petersen-circulation.md#finite-exact-classifier).
The responses themselves depend on the choice of names.

## Why open paths retain information lost by octagons

Every directed cut reversal changes the sign vector by a gradient,
invisible to all closed walks. In particular the octagon circulations
alone resolve [nine groups](tournament-five-petersen-circulation.md#exact-reconstruction-and-its-loss).
An open path reads the potential difference at its endpoints as well.
The five paths above end in all four other residue classes. This is
necessary for a common start. If a residue is missed, reverse the cut
from a single source there to a strong tournament on the other four
vertices. No reading changes, but the source becomes a sink.

There is also a linear inverse valid for arbitrary real skew weights,
using ten paths. Put \(X_i=v_{i,i+1}\), \(Y_i=v_{i,i+2}\) with
skew extension and subscripts modulo five. Write \(A=\sum X_i\),
\(B=\sum Y_i\). For each \(i=0,\ldots,4\) read \(P_i\) on
\(W_i(6,-4,6)\) and \(Q_i\) on its quarter-turn around \(i\),
which exchanges shores and sends index \(r\) to \(i+57(r-i)\).
Counting complete pentagon turns and the leftover edges gives
\[
 P_i=A-B+X_i+Y_{i+1},\qquad Q_i=A+B+Y_i-X_{i+1}.
\]
The sums give \(6A-4B\) and \(4A+6B\), invertible with determinant
52. After subtracting \(A-B\) and \(A+B\) respectively, call the
results \(p_i,q_i\). Then
\[
 p_i-q_{i+1}=X_i+X_{i+2},\qquad q_i+p_{i+1}=Y_i+Y_{i+2}.
\]
With \(S\) denoting forward shift, the inverse of \(1+S^2\) is
\(\tfrac12\sum_{j=0}^4(-S^2)^j\), since \(S^5=1\). This explains
how the diameter paths recover both components of the horizontal data.

The octagon reading itself is a difference of two diameter readings.
Subtract the response on \(W_i(6,-4,0)\) from that on \(W_i(6,-4,1)\).
The result is \(X_i+Y_{i+1}-X_{i+2}-Y_i=2c_i\).
Here the four negative inner steps act as one positive step on the
residue indices after removal of a full turn. Thus the information
recovered by comparing paths with the same endpoints differs from
what is recovered by retaining their actual values.

## Exhaustion and negative controls

The [checker](../04-computation/experiments/tournament_five_petersen_diameter.py)
traverses the full graph from every vertex by breadth-first search and
enumerates every shortest path to every point at distance twelve.
There are four such points from each start and 24 directed paths
to them in total per start. All 6,000 paths produce 80 linear forms up
to overall sign, 20 for a single start. It independently obtains the
same forms from the four integer displacements, every horizontal split
and the shore exchange. Translation and the quarter-turn are transitive
on starting vertices and act by relabeling on inputs. A single fixed
start therefore suffices for the lower bound with a common start.

For fixed paths it suffices to test the 28,762 distinct vectors
\((v-w)/2\) up to sign from pairs of different isomorphism classes.
Encode them by balanced ternary, injective by reduction modulo three
and induction. For each query record its zero set among these vectors.
All \(\binom{80}{4}=1,581,580\) intersections of four zero sets are
nonempty. Among \(\binom{20}{5}\) choices from a single start, 74
identify the class and 44 recover the full labeling.

For adaptive paths let \(F(S,d)\) mean that the target can be
determined on a set \(S\) of inputs with at most \(d\) further readings.
It is true on a single target value, and false at depth zero otherwise.
At positive depth it holds exactly when some available form \(f\)
has \(F(S\cap f^{-1}(b),d-1)\) true for every realized value \(b\).
This partitions the full input set at each query, without any
assumption that different labelings are interchangeable. The checker
uses this recurrence for the two impossibility statements and
replays the successful four-query tree on every labeled input.

    python3 -B 04-computation/experiments/tournament_five_petersen_diameter.py
    python3 -OB 04-computation/experiments/tournament_five_petersen_diameter.py

## Boundaries and companion constructions

The [octagon reversals](tournament-five-petersen-octagon-flips.md)
use Petersen **vertices** as pair names. The circulation calculation
uses horizontal **edges** as pair names after spoke contraction.
Both yield precisely nine groups before a three-valued distinction
by the number of sources minus sinks. The [125-state score quotient](tournament-five-gaussian-score-transport.md)
is a third map. There a nonlinear identification can exchange a
Gaussian quarter-turn with scalar doubling, but this cannot be lifted
to the twelve classes with reversal as its square. The actual
relabeling by two on five vertices has a different action.

At 27 the analogous two-shore reduction modulo three gives a triangular
prism and contracts to a doubled triangle, missing the ten comparisons.
The degree-two cycle \(C_{27}\) has a different diameter problem.
The obstruction to the Gaussian rotation is already visible in the
absence of a square root of \(-1\bmod3\). The equality of the two
twelves by itself gives no correspondence between distances and classes.
