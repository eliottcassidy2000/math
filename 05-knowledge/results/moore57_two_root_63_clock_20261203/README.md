# Two-root 63-cycle census and the 7–21–63 return probes

All statements about degree 57 are conditional on a diameter-two Moore
graph of that degree. No such graph is constructed or excluded here.
For branch-ring notation and the one-root transfer see
../moore57_fibonacci_triangular_branch_cycles_20261128/README.md.
This is also distinct from the heptagon detour construction
../moore_57_heptagon_63_detours_20261127/README.md.

## Exact overlap between two roots

Write d for the degree, q=d-1, and V=d^2+1. An all-detour cycle from
a root r is a simple cycle of length 3m that encounters m neighbors
of r at every third position and no other neighbors of r. It is
equivalently a 3m all-detour lift of an m-branch ring, for m>=3.
A cycle has at most three such roots: once the every-third class
is specified, any two of its members have at most one common neighbor.
Two such roots cannot be adjacent, since a cycle edge between their
two classes would complete a square through the two roots.

Fix distinct nonadjacent roots r,s, with unique common neighbor w.
The sets H=N(r)-{w}, A=N(s)-{w} each have size q. They are matched
bijectively, because every h in H has a unique common neighbor with
s, lying in A, and symmetrically for each member of A. Write the
matched pairs as h_i,a_i. For i!=j, let b_ij be the unique common
neighbor of a_i and h_j; these endpoints are not adjacent. The
b_ij are all distinct, as any vertex other than r,s has at most
one neighbor in either H or A. To see they are outside
H union A union {w,r,s}, recall that H and A are independent,
and no member of either is adjacent to w.

Given an oriented m-cycle of distinct indices, replace each
transition i -> j by h_i, a_i, b_ij, h_j. The result is simple,
has r and s as roots, and is recovered uniquely by orienting a
two-root cycle so the r-phase immediately precedes the s-phase.
Conversely these uniqueness rules force the displayed contacts
in any cycle counted from both roots. Thus per unordered r,s
there are exactly (q)_m/m such cycles for m<=q, and zero otherwise.

Let S_m be the number of (cycle,root) incidences, and T_m the number
of cycles with all three root phases certified. Then the exact
number in this family is S_m-D_m+T_m, where
D_m=V*d*q/2 * (q)_m/m counts (cycle,unordered root pair)
incidences. Unlike dividing by 3, the subtraction removes exactly
the observed type of overlap, with the separate correction T_m.

## A derangement on 56 or 54 addresses controls a third root

For fixed r,s, set X=N(w)-{r,s}. No member of X is a cell b_ij:
it already shares w with r,s so cannot touch H or A. The cell
grid and X exhaust the common nonneighbors of r,s other than the
roots. Indeed they are disjoint, and their sizes q(q-1)+(d-2)
equal V-2-(2d-1). Let t be a candidate third root. Use the arrow
i -> j when t is adjacent to b_ij. Two such arrows cannot use the
same row or column, since two neighbors of t would then have a
second common neighbor a_i or h_j. There are no diagonal arrows.

If t belongs to X, all its neighbors except w lie in the grid;
hence these arrows are a fixed-point-free permutation on q
addresses. Each grid cell has exactly one neighbor in X, from
its unique common neighbor with w. Thus the d-2 permutations
from X even partition the entire off-diagonal grid.
If t=b_pq (here p,q denote distinct indices), it has one neighbor
in each of H,A,X and its other d-3=56-2 neighbors in degree 57
are cells. It cannot hit a grid cell in row p or column q by a
triangle through a_p or h_q. It cannot hit row q or column p
by a square via the matched pair h_q,a_q or a_p,h_p.
Thus exactly the two addresses p,q are absent, and the arrows
are a fixed-point-free permutation on all other addresses.
A length-m orbit of this permutation is precisely one physical
3m-cycle rooted at r,s,t; conversely the forced contacts give
the orbit. Use a fixed choice of r,s for each unordered root
triple to count T_m exactly.

When r,s,t have common neighbor w, the same cycle has TWO different
descriptions: a leaf-only cycle repeatedly crossing the three
branches r,s,t of w, and the all-detour cycle over m branches
seen from each of r,s,t. The permutation above is the triangle
return map at w, in the h_i coordinates. This is an exact
three-branch to m-branch equivalence, not just matching lengths.

If F_j counts fixed points of the j-th power of the third-root
permutation and c_j is its number of j-cycles, then for degree 57
(on at most 56 addresses):
  c_7  = (F_7-F_1)/7,
  c_21 = (F_21-F_7-F_3+F_1)/21,
  c_9  = (F_63-F_21)/9.
These follow from F_j=sum_{l|j} l*c_l; there are no 63-orbits
on 56 addresses. Thus the clock picks out three-root physical
21-, 63-, and 27-cycles respectively. A 63-step probe is not
itself a physical 63-cycle counter; the 21-slot orbit is what
makes the physical 63-cycle.

## Conditional degree-57 numerical bound

At m=21, let R=(57)_21/42 be the number of undirected branch
rings through a fixed root. The prior ring transfer gives
S_21=3250*R*(55^21+1)-sum f across roots and rings. Its
fresh insertion ledger proves the mean f<=56/37, while f>=0.
The overlap just computed is exactly
D_21=5,187,000*(56)_21/21.
Independent root triples number 5,187,000*3135/3=5,420,415,000
by the common-nonneighbor count, and each third-root permutation
has at most two 21-orbits. Thus 0<=T_21<=10,840,830,000.
Consequently this single family contains more than 2.9748e73
distinct simple 63-cycles if the graph exists, versus the earlier
bound >9.91e72 obtained by dividing S_21 by 3. Neither estimate
asserts an induced cycle. These are bounds on a particular family;
no corresponding upper bound on ALL simple 63-cycles is asserted.

## Small control and a separate transport filter

The executable constructs Hoffman–Singleton directly and checks
its parameters. For m=3 its 220,500 root incidences subtract
42,000 pair overlaps and add zero triples, giving 178,500 cycles
in this specific 9-cycle family. It checks every nonadjacent
root triple: common-neighbor triples have permutation type 2^3
and the others type 4. Thus the smaller Moore graph has three-root
12-cycles, but no three-root odd cycles in these families. This
is a calibration, not a general parity obstruction for degree 57.

If the transport at a common neighbor w is contained in a
Gewirtz-type group (the full Gewirtz automorphism group is an
extension of PSL(3,4) of index 4), then no triangle return there
can have a 21-cycle or a 9-cycle. Any element whose order is
divisible by 21 or 9 would have an odd-order power with that
divisibility, lying in PSL(3,4). A lift to SL(3,4) with an order
multiple of 7 or 9 must act irreducibly on the three coordinates:
in dimensions one and two the odd eigenvalue orders divide 3
or 15, with unipotent part a 2-power. The determinant-one
irreducible field torus is the norm kernel in F_64^*, of order 21,
and passage to PSL divides it by its scalar subgroup of order 3.
Thus the relevant projective order is at most 7. Using the
repo's previous primitive-group filter, a measured 21- or
9-slot orbit on a branch triangle would therefore force the
natural A56/S56 possibilities at that chart root. No such orbit
is forced by this argument. For the Gewirtz group structure see
Brouwer's table and Brouwer–Van Maldeghem, Strongly Regular Graphs,
Section 10.20: https://aeb.win.tue.nl/graphs/Sims-Gewirtz.html .

Replay: node check.js.
