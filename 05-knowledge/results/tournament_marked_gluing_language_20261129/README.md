# A tournament language for gluing: marks, contacts, and lost information

**PROVED:** a switchable odd-cycle compiler with an exact vertex
budget in its stated model; a cyclic obstruction invisible to
every proper subproblem count; extraction of the marked answer
from ordinary Hamilton-path deletion data.
**CITED and applied:** the join-tree principle and the
Rédei–Berge expansion. No claim that the unmarked path count
universally encodes constraint problems or proves Chan–Pak.

## The principle

The common object is a system of **local choices that have to
agree on shared data**. The important difference is not
"graph versus number theory." It is the difference between
an available choice, a compatible family of choices, and
the readout of that family. Each forgetful step can lose
different information.

A useful tournament vocabulary is:

* **Mark:** one local witness, with its actual boundary labels.
* **Contact:** a shared site that forbids taking two witnesses
  together. It expresses disagreement, not resemblance.
* **Gate:** an arc whose reversal enables or disables a mark.
* **Pack:** one compatible choice from each chart. It is
  stronger than nonempty local tables.
* **Transport:** when one boundary determines the next
  bijectively, carry the actual label forward. A closed route
  must return to the same label.
* **Readout:** apply the desired statistic only after
  gluing. Equal totals need not have the same marks, and
  different readouts need not be interchangeable.

Here is an exact theorem behind that vocabulary.

## 1. Compiling compatibility into switchable tournament cycles

Take finite tables $R_i$ of permitted partial assignments to
sets of variables $S_i$. A global witness is a choice of
one row per table with agreement whenever their variables
overlap. Let the **conflict graph** have a vertex for every
marked row. Connect two rows if they belong to the same table
or disagree on a shared variable. Then a global witness is
exactly an independent choice of one vertex from every table.
This is the marked version of a relational join. There is
no restriction on the values in the tables.

More generally, take any conflict graph $G$ with $n$ vertices
and choose a family of cliques covering its edges. Use one
shared tournament vertex per clique (so a clique means one
contact shared by all of its marks). For a mark $i$ give it
a **private** entrance and exit vertex, put them and the
contacts containing $i$ into its support, and add one private
pad if necessary to make the support odd and of size at least
three. Let all entrances come first in a single total ordering,
then contacts and pads, then all exits. Initially all arcs
are forward. Independently on each mark, reverse the arc from
its entrance to its exit to turn the mark **on**.

1. On a mark's own support the induced tournament is transitive
   if off. If on, it is transitive except for the last-to-first
   arc. It has **exactly one spanning directed cycle**, because
   after taking that arc the rest of the traversal must be
   increasing. That cycle has odd length and is the marked one.
2. Supports meet exactly at conflicts. Thus the enabled marked
   packs are exactly the independent sets of the enabled induced
   subgraph of $G$. Other directed cycles may be present in the host.
3. In a table problem, give each mark in table $i$ the weight
   $y_i$. The coefficient of $y_1\cdots y_k$ in the marked
   packing polynomial is the exact number of globally
   compatible tuples for the $k$ tables. Partial coefficients
   count the corresponding subproblems.

The backwards arcs form a matching in a single fixed ordering,
and all enables are literal single-arc edits, not a change of
encoding. Treating *one clique* as one contact is useful: three
mutually exclusive marks require only one shared vertex and
three two-vertex gates, not three pair-specific contacts.

**Budget theorem for this model.** If the clique cover, with
multiplicity allowed, has size $c$ and mark $i$ belongs to
$d_i$ of its cliques, the construction uses
$$
2n+c+\#\{i:d_i\text{ is even}\}.
$$
Minimizing this expression over edge clique covers is exact
for representations with distinct private gate endpoints
and odd marked supports. In any such representation, each
shared vertex defines a clique of the conflict graph, and
these cliques cover all conflicts. After removing shared
vertices and the two gate endpoints, an even $d_i$ requires
at least one private pad for that mark. Conversely the
ordered construction realizes the bound for any cover.
There is no complexity or minimum claim for unmarked or
different types of tournament encodings.

This extends the repository's
[marked-pentagon compatibility work](../moore_pentagon_residual_spectrum_20261128/README.md).
In a Moore construction, this compiler expresses the
permission to combine partial matching rows. It does not
create any new permissible rows and does not solve their
radius-two constraints.

## 2. When local compatibility is enough, and the precise loop failure

For tables on a tree with the **running-intersection** property
(each variable's set of tables is connected), equal projections
of neighboring tables on their common variables suffice.
Start with any row at the root. Extend along each tree edge
using the equal projection, so that every chosen child row
agrees with its parent. A variable shared by two distant
tables is carried along their whole connecting path, hence
all occurrences agree. In particular every root row can be
extended. This is the constructive part of the classical
[join-tree principle](https://doi.org/10.1145/800076.802489).

Loops can defeat **every proper-subproblem count at once**.
For a cycle of $k\ge3$ contacts, let each boundary label
lie in a set of size $s$, and let each local table enforce a
bijection from one boundary to the next. For any proper subset
of selected tables the components are paths; each nonempty
path has $s$ choices, one per initial label. Therefore the
entire marked packing polynomial below degree $k$ is independent
of the actual bijections. But the degree-$k$ coefficient is
the number of fixed points of their product around the loop.

For binary labels, all identities versus one interchange
give identical counts on **every proper set of marked charts**
and whole counts 2 versus 0. With a distinct variable for
each chart their polynomials differ by exactly
$2y_1\cdots y_k$. This holds at arbitrarily large $k$.
Using one shared contact per incompatible pair, both instances
compile into tournaments on $7k$ vertices: $2k$ rows, $3k$
conflicts, each row meets three, and $4k$ private gate
endpoints. At $k=3$, the marked degree profiles are
$(1,6,6,2)$ and $(1,6,6,0)$. Three same-sized tables, the
same one- and two-chart counts, but different closure.

More generally for connected networks of bijections, transport
labels from a chosen root along a spanning tree. The remaining
edges are closed-route tests, and legal root labels are
**common fixed points of all their loop transports**. Changing
label conventions conjugates those transports, with no change
to the solution count. This is the exact common tool behind
[Moore sheet transport](../moore57_switching_flags_20261124/TRANSPORT.md),
Collatz return words, and monodromy. Moore also has the
stronger entrywise requirement that *different* routes cover
destinations without collision. That requirement does not
reduce to a single fixed-point count.

## 3. An exact bridge to ordinary Hamilton paths, with a boundary

In the squarefree algebra $z_v^2=0$ on tournament vertices,
put
$$
\mathcal H_T(z)=\sum_{U\subseteq V(T)} H(T[U])\,z^U.
$$
The [Grinberg–Stanley expansion](https://arxiv.org/abs/2307.05569)
and the [seven-term deletion analysis](../seven_term_tournament_torsion_defects_20261129/README.md)
give
$$
\log\mathcal H_T(z)=\sum_v z_v+2\sum_{U}c_T(U)z^U,
$$
where $c_T(U)$ counts spanning directed odd cycles on the
induced support (zero for even sets or size less than 3).
Products on overlapping supports vanish, so the exponential
enumerates disjoint cycles and unused single vertices.
Filter the logarithm to the marked supports, put coefficient
$y_i$ instead of 2 for each support detected as on, and exponentiate
in the same algebra. Summing the resulting coefficients
over the squarefree monomials gives exactly the marked packing
polynomial of section 1. The gates made $c_T(S_i)$ exactly 0
or 1; competing unmarked cycles on the same support do not
contaminate that test.

In fact the on/off state can also be read from **one** scalar
$H(T[S_i])$ per known mark support. It is 1 when off and
$1+2^{|S_i|-2}$ when on: every odd cycle uses the reversed arc,
and its interior is any odd-sized subset of the other sites.
What still makes the full calculation nontrivial is how the
supports overlap. The family of induced path counts plus marks
really does encode the join. The **single unmarked total**
$H(T)$ counts all odd-cycle packs, including unmarked,
mixed and shorter cycles. It is not the marked packing
polynomial. “Erase the marks without losing the target”
is a concrete construction problem, not something this
compiler settles.

**A literal loss at height 23.** Use the order $0<1<\cdots<5$.
Reverse exactly the two pairs in each row below and mark the
two displayed supports. Every support is a directed triangle
with its own private backward arc.

| Backward pairs | Marked supports | Whole $H$ | Two-mark pack? |
|---|---|---:|---|
| $(0,4),(2,5)$ | $\{0,1,4\},\{2,3,5\}$ | 23 | yes |
| $(0,3),(1,5)$ | $\{0,2,3\},\{1,2,5\}$ | 23 | no |

Their sorted score lists are respectively $(1,2,2,2,4,4)$
and $(1,1,3,3,3,4)$, so even the hosts are nonisomorphic.
Both marks have the same individual path count 3 in both
rows, but the joint packing coefficients differ by $y_1y_2$.
Both even have the same ambient counts: five directed triangles,
four directed pentagons, and one disjoint pair of triangles. Thus
the same path count is $1+2(5+4)+4=23$ in both, and the whole
odd-cycle-length packing inventory agrees. The disjoint ambient
pair is the selected pair only in the first row. The loss is
physical incidence, not an omitted cycle-length total.

## 4. What the language explains across the repository

| Source | Mark and shared contact | What the cheaper readout forgets |
|---|---|---|
| [Square-sum signature space](../square_sum_fano_moore_trades_20261129/README.md) | An exact reflection word, with arrival vertex shared with the next step | A parity signature remembers none of the visited-set guard. All 32 signatures have simple circuits before the first Hamiltonian necklace, which realizes only zero. |
| [The 23-adic curve and two growing tournament chains](../signed_unit23_shifted_squares_20261129/README.md) | A residue branch plus its first lift coefficient | A curve point lifts even when the literal middle $+1$ target cannot; the tournament has a unit digit direction but no exact height selector. |
| [Quintic Pollock packets](../quintic_tate_fermat_pollock_packets_20261129/README.md) | A positive integer index with its orbit label, shared across all prime tests | Passing every residue test without a shared size bound is not finding five small indices for the same target. |
| [Lonely-runner active contacts](../catalan_carmichael_torus11_runner_20261129/README.md) | Feasible arcs, all bound to one time $t$ | Independent optimal times do not glue. Keeping both sets changed the margin to $2/11$, not the better individual margin. |
| [Planar Jacobian and the degree-11 torus](../catalan_carmichael_torus11_runner_20261129/README.md) | The same exponent map and boundary across charts | Bijectivity on some finite tori can hide degree eleven; the ordinary differential and boundary conditions are separate tests. |
| [Knot and genus-five curves](../catalan_torus_knot_fixed_field_20261129/RANK-AND-PLANE-KNOTS.md) | The sheet action, branch labels, and rational divisor classes | All binary point counts agree, while rational ranks differ. Equality after reduction cannot be substituted for equality of marked arithmetic. |
| [Moore radius-two transport](../moore57_switching_flags_20261124/TRANSPORT.md) | The same matching at every occurrence of a branch pair | Two rows that pass in isolation need not extend while preserving previous matches. |

A simple bounded-witness rule turns this distinction into a
test strategy. For a prescribed integer target, first specify
a **single finite pool of legitimate witnesses**. If for each
$k$ some witness in that same pool realizes the target mod
$p^k$, then one witness realizes it exactly: the allowed subsets
of the finite pool are nested and nonempty. Without a fixed
pool the witnesses can escape to larger sizes, as in the
modular chain constructions. For positive Pollock tuples the
natural pool already comes with a cube-root bound; for tournament
inverse work a comparable active-size bound on the allowed
chart is a serious missing ingredient.

The next useful move is not to translate more problems merely
by relabeling their numbers. It is to find an **intrinsic support
test** so that the forbidden unmarked cycles in section 3
vanish or contribute a fixed, invertible correction. That
would turn the language from a way of comparing obstructions
into a way of constructing absolute Hamilton counts. The
known gaps 7 and 21 do not follow from the marked compiler.

## Replay

Run python3 replay.py. It checks small loop instances and
their switchable hosts, verifies the selected logarithm
coefficients from ordinary induced path counts, and checks
the one-contact representation of three mutually exclusive marks.
