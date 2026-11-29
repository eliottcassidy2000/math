# Square-sum cycle parities, the Fano plane and nonlocal Moore trades

**FINITE-EXACT** for square-sum graphs through 32; **PROVED conditional
implications** for rooted Moore charts. Not a degree-57 construction or
nonexistence result, and not a Chan–Pak coverage claim.

Inheritance: [THM-4510, reflection matchings](../../../session211/square-sum-port-bridge/sources/THM-4510-sum-graphs-as-reflection-orbits-pythagorean-zigzags.md)
preserves entire numerical words. [The marked-ports color hostile](../session40_marked_ports_square_sum_20261023/square-sum/COLOR_WORD_BOUNDARY.md)
shows why a coarsened word is not a path decoder. The [order-11 orientation cube and elliptic ties](../elliptic_point_tournaments_4_10_11_20261129/README.md)
provide the two new target spaces. [Rooted holonomy and the five-dimensional constraint](../moore57_switching_flags_20261124/TRANSPORT.md)
already rule out uniform packet constructions, but do not quantify the
cost of departing from uniform transport. That cost is the Moore target here.

## 1. A genuine map from square-sum circuits to 32 orientation rules

Let Q_n have sites 1 through n and a contact xy when x+y is a square.
For n at most 32 its six contact types are k=2,...,7, where x+y=k^2.
Record a walk by the parity of its six contact-type counts. Label the
six bits by e_2,...,e_7. A closed walk crosses the even/odd vertex cut
an even number of times, so its signature is in

    W = {z in F_2^6 : z_3+z_5+z_7=0}.

This is an exact, walk-induced reason for **five bits**. It does not
come from assigning the integers 1,...,32 arbitrary binary labels.
Forget the dependent bit 7 and send k=2,...,6 to difference pairs
±(k-1) in the additive group of F_11. Relative to any fixed circulant
rule (for instance Paley), flip exactly the marked difference pairs.
This identifies W with the 32 rules on 11 fixed labels. The fifth
coordinate projection is a chosen identification, not an isomorphism
between the square-sum graph and the orientation cube. Concatenating
walks adds masks. When the graph is connected, concatenations can all
be based at the same vertex: travel to a circuit and retrace the
connecting path on the way back, so its two copies cancel modulo 2.

The ranks of the closed-walk signature spaces jump precisely at:

| First n | Rank | Number of signatures |
|---:|---:|---:|
| 15 | 1 | 2 |
| 19 | 2 | 4 |
| 20 | 3 | 8 |
| 25 | 4 | 16 |
| 29 | 5 | 32 |

At 29, five independent signatures are **235, 246, 26, 347, 2567**,
where a string denotes the set of roots with odd multiplicity.
The replay gives a specific simple circuit for each. For the upper
bounds at earlier n, assign a vertex potential by summing colors on
the unique forest path from its component root. For edge xy, its
signature XOR both endpoint potentials is the signature of the
corresponding fundamental closed walk. These generate the full image
since subtracting the fundamental circuit for every non-forest edge
leaves an even-degree subset of a forest, hence nothing.

More is true than abstract spanning:

| n | Simple circuits | Distinct signatures | Zero signatures | Fewest circuits per attained signature |
|---:|---:|---:|---:|---:|
| 20 | 4 | 4 | 0 | 1 |
| 21 | 8 | 7 | 0 | 1 |
| 22 | 18 | 8 | 2 | 2 |
| 25 | 150 | 16 | 12 | 4 |
| 29 | 1,788 | **32** | 89 | 20 |
| 32 | 6,650 | **32** | 260 | 125 |

All 32 rules already have a **single-circuit** witness at n=29.
But if a circuit must use all vertices, the first necklace is at
32, it is unique up to rotation and reversal, and it has signature
zero. Its counts in the colors 2,...,7 are (0,2,4,6,12,8).
Explicitly its cyclic order is
`1,8,28,21,4,32,17,19,30,6,3,13,12,24,25,11,5,31,18,7,29,20,16,9,27,22,14,2,23,26,10,15`.
Earlier orders 3 through 24 have no necklace: through 14 the graphs
are forests; at 15 through 24 there is a vertex of degree less than
2 (checked by the replay). Thus the first spanning circuit is not
a representative way to see the 32 patterns. The exact word still
reconstructs its vertices via x -> k^2-x; the parity projection does
not preserve endpoints, simplicity, or Hamiltonicity. On the
tournament side each bit flips an eleven-arc orbit, not one arc.
Neither single-circuit coverage nor the four earlier circulant
classes amount to hitting a prescribed Hamiltonian path count.

## 2. The Fano plane is at Q_20, and elliptic ties describe its lines

The rank-three signature space V of Q_20 has eight states, with
the seven nonzero masks as points of PG(2,2). Its lines are exactly
the triples a,b,a+b. Put a=235, b=26, c=3456. At Q_20 the four actual
simple circuits have signatures **a,b,a+b,c**: one line and one point
off it. At Q_21 the three remaining nonzero masks appear as simple
circuits, and at Q_22 zero also appears. Thus the Fano plane is
already visible in the first 32 graphs, with an exact distinction
between linear generation and realization by one simple circuit.

For the elliptic construction, P,Q lack an arrow precisely when
Q-P belongs to E[2] among the points being used (over a real field
with the sign orientation). For the full point group the missing
classes are affine translates of size 1, 2, or 4: point, affine
line, affine plane. Here the actual Klein four supplies three
nonzero directions. Identify that two-dimensional direction
space with a subspace U of V. Then U minus zero is one Fano line,
and its four-point complement V outside U is an affine U-torsor.
Each of the three nonzero directions partitions these four points
into two disjoint pairs. Conversely the three perfect matchings
of four points reconstruct the three directions up to their names.
The Fano plane organizes all seven ways to choose a two-dimensional
direction space inside the rank-three ambient space; a single
elliptic curve does not acquire rank-three 2-torsion. In the actual
Q_20 witness case, the line is span(a,b) minus zero and the point
c chooses one point of the affine complement; the other three
simple witnesses are precisely the missing affine translates.

This is deliberately not an order-5-equivariant identification of
a Fano plane in the orientation cube. With Paley as origin, the
order-five square multipliers rotate the five difference-pair
coordinates regularly. Their fixed-point space is one-dimensional.
An invariant three-space would have trivial action since GL(3,2)
has order 168, not divisible by 5; hence it would be contained
in the one-dimensional fixed space. The square-sum filtration
selects its Fano plane by its marked colors, not by an intrinsic
symmetry of the 11-site tournaments.

## 3. How many matchings must break one common sheet symmetry?

Use the [rooted chart and matching notation](../moore57_switching_flags_20261124/TRANSPORT.md):
there are d branches with d-1 slots each, and a perfect matching
between each pair of branches. Normalize the labels via the matches
from branch 0, making all those matches identity maps. Call a pair
changed when two charts on the same marked slots use different
matching maps there. Call a branch clean if none of its matching
pairs change. These definitions keep the branch heads and root
fixed and are not graph isomorphism invariants.

**Trade lemma.** Suppose both charts satisfy the same diameter-two
Moore law. Let b be the number of branches incident to a changed
pair, q=d-b the number clean, and assume the charts differ. Every
slot whose contacts change loses and gains at least q+1 leaf
neighbors. In particular every vertex of the changed-pair graph
has degree at least q+1, so (bgelceil(d+2)/2ceil) and
the number of changed pairs is at least
(lceil b(d-b+1)/2ceil).

**Proof.** Let y lose neighbor x in branch i. For a clean branch k
let w_k be the unique neighbor of x in k. In the old chart y and
w_k are nonadjacent and their unique intermediate vertex is x.
The whole adjacency row of w_k is unchanged. The new chart must
give y and w_k a new common neighbor z_k, and y must have gained
z_k since otherwise it was already an old common neighbor. If two
clean branches use the same z_k, then x and that z_k have the two
distinct common neighbors w_k in the old chart, impossible. None of
the z_k is in branch i because the unchanged row of w_k already
contacts x there. Yet y must also gain a replacement in branch i.
This gives q+1, and each gained slot is in a distinct branch.
The degree bounds follow by counting endpoints and comparing
q+1 with b-1.

**Fano application.** Since (56=7cdot8=14cdot4), two tempting
templates are seven copies of F_2^3, or fourteen copies of the
four-point affine plane. Apply a nonzero uniform translation to the
slots of all branches, leaving the heads and root alone, and compare
the original chart with its relabelled chart. Branch 0 is clean.
This cannot leave the whole chart unchanged: the rooted pointwise
stabilizer is trivial by the inherited trace argument. In the
fixed-point-free slot case it takes one line: the relabeling would
fix exactly 58 vertices, have zero adjacency-weighted trace, and
force the trace on the 7-eigenspace to be (399/15), not an integer.
The trade lemma now gives, **for every nonzero chosen translation**:

- At least **30** branches are incident to a matching not commuting
  with the translation.
- If b branches are incident, at least
  (lceil b(58-b)/2ceil) matching pairs fail, with 30 ≤ b ≤ 56.
  In particular at least **56** pairs fail and the bound is **420**
  if b=30.
- Failed matching pairs change at least two matching edges each;
  hence at least **112 old adjacency edges** must be absent from
  the translated chart.

The same lemma applies to any uniform nonidentity sheet permutation
in the normalized chart whenever it is not an automorphism. At
degree 7 the replay tests the 15 uniform transpositions in one
normalized Hoffman–Singleton chart: each changes exactly 12
matching pairs. At degree 3, genuinely invariant uniform transport
is possible: in the Petersen graph on 2-subsets of a 5-set with
disjointness adjacency, swapping the root's two labels fixes its
three neighbors and simultaneously swaps the two slots in each
branch. Thus the hypothesis of a nonempty trade matters.

The new bound rules out a common translation with just a few local
exceptions. It does not rule out independently relabelled local Fano
packets without a common translation, a general asymmetric chart, or
the graph itself. It also is not the off-branch exact-converse
optimization: there is no conversion from its pair distance to
this particular commutation defect. The clean-branch proof uses
entrywise unique intermediates, not just a spectral moment. This is
the point at which the analogy to square-sum signature transport
breaks in a useful way: a signature may survive many different
circuits, but a Moore chart has to use the same physical contact
consistently across all its two-step tests.

For the original branch-matching formulation see
[Smith and Montemanni, cyclic derangements](https://doi.org/10.3390/axioms15050332).
The quantitative lemma concerns rooted-chart comparisons and is
independent of [Ishida's stronger automorphism preprint](https://arxiv.org/abs/2606.29183).

## Replay

Run `python3 replay.py`. Fundamental circuits in an edge-bit forest
basis generate every even-degree edge set once. Connected nonempty
sets with all used degrees two count exactly the undirected simple
circuits; a separate DFS checks necklaces up to reversal.
