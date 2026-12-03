# Optimal variable-mark score encoding and exact finite products

This extends [the fixed-mark GRH compiler](../grh_triangle_invisible_score_compiler_20261203/README.md).
The analytic input is unchanged; no proof of GRH. We independently
replayed the following constructions.

## A single B^4 dial on 19B-13 vertices

For B>=2, use B-1 copies of each of the gains 1,B,B^2,B^3
(two-state four-mark groups). There are 16(B-1) marks, B
shared transit vertices and 2B+3 shared calibrators. Orient
the four-mark groups in an ordinal sum, each internally
transitive with degrees 3,2,1,0. For parameters s,r,t<=B
the first s transit vertices beat marks 0,1 and lose to 2,3;
the other transits beat all the marks. Give the four marks
respectively 0,1+r+t,2+r,3+t wins against calibrators.
This sets local outdegrees (3,3+r+t,3+r+s,3+t+s) plus the
common ordinal shift. Flip those four incident arcs at
each of the first s transits to add (s,s,-s,-s) to the
four marked scores. Each transit's degree is unchanged,
even when several groups activate; all groups have disjoint
sets of flipped edges and calibrators never change.

For a group, write the two recipient old degrees as
(a,a+r+t) and two donor new degrees as (a+r,a+t). Their
first moments agree; their squared sums differ by 2rt.
The difference of the shifts of these pairs by s therefore
preserves the first two moments and increases the cubic
score by srt. Choose parameters (1,1,1),(B,1,1),(B,B,1),
(B,B,B) for the four base-B places. Every digit is the
number of those B-1 toggles activated, so all q in
[0,B^4-1] are obtained. Reverse endpoints for negative gains.

This gives O((1+|q|)^(1/4)) vertices, and that exponent
is optimal if the number of marks can grow: a tournament
on N vertices has at most N marks, each of cubic score
at most Theta(N). The earlier cube-root exponent was sharp
with a fixed mark count, and remains so under that condition.
The checker exhausts all 256 states on the 63-vertex B=4
board. The endpoints have 5472 cyclic triangles each, and
the second-degree identity confirms the same across all 256
states. In the prior GRH encoding a dominant modulus R
then gives order comparable to R^(n/4) in the old short
windows if we use this compiler for both coordinates.
The passage to bounded-order streams is unchanged.

## Unmarked induced readouts, and why the simultaneous toggle matters

Let T_0,T_+,T_-,T_s count the four types on four vertices:
transitive, a directed triangle plus an outside source,
a directed triangle plus an outside sink, and strongly
connected. If d is outdegree and dbar indegree, then
sum binom(d,3)=T_0+T_+ and sum binom(dbar,3)=T_0+T_-.
Their sum is 2 binom(N,4)-(N-3)C_3, because the four types
contain 0,1,1,2 directed triangles. On a triangle-preserving
move the difference of those two sums therefore changes by
twice the outdegree sum's change. In these constructions
unmarked degrees do not change, so q is half of the change
in T_+-T_-, an isomorphism-invariant census with no marks.
The checker confirms the difference is 510 at q=255.

A single arc reversal preserving triangle count must swap
its endpoint outdegrees: reversing a winner u to a loser v
changes sum binom(d,2) by d(v)-d(u)+1. If this is zero the
outdegree multiset is unchanged. Thus the useful simultaneous
toggles cannot be factored into single flips each individually
preserving triangle count with a nonzero global score gain.

## Exact multiplication, paid for by the degree of the readout

For any choice of marks put P_T(z)=sum_(marked v)(1+z)^(d^+(v)).
The difference D_T=P_T1-P_T0 for a move with gain g is
g*z^3+O(z^4), since marked cardinality and first two moments
are fixed and binom(d,3) differs from the cubic score by
degree two. When unmarked degrees stay fixed we may also
use all vertices as marks, with the same leading term.

The lexicographic tournament T[U] has vertex degrees
m*d_T(v)+d_U(w), where m=|U|. Marking the Cartesian product
of the marks gives

    P_(T[U])(z)=P_T((1+z)^m-1)*P_U(z).

For moves with gains g,h take the alternating difference
across the four product boards. It is
D_T((1+z)^m-1)*D_U(z). Every term below degree six vanishes
and the degree-six coefficient is exactly m^3*g*h.
All four boards have the same triangle count
m^3*C_3(T)+|T|*C_3(U): cross-copy triangles use three
distinct copies. For all-vertex readouts, the degree-six
coefficient is the alternating count of seven-vertex
sets having an internal source. Likewise k factors yield
a (3k+1)-set source count with a known normalization.
The checker recovers 2*3 from the unmarked count, using
an inner order of 25. This is an exact finite product of
two graph-derived numbers, not a bound for an Euler product:
the readout degree and the board order grow with the number
of factors. The missing step for GRH is still uniform analytic
control rather than formal finite multiplicativity.

Replay: node check.js.
