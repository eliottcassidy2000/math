# Round 2: Adaptive lock trees, signed quotient, and modular grid

**Status.** Statements below are proved; the replay is a finite independent check.
This is an extension of [the poset partner](README.md) and [the defect DP](ROUND-1.md).
It does not realize new Chan–Pak values. Three distinct maps remain distinct:
Hamiltonian-path presentation fibres, marked-frame orbits, and ordinary unmarked
isomorphism classes.

## 1. When can the lock tree be chosen without a mark?

A lock tree is any spanning tree of unordered pairs, with directions read from
T. Its orientations are automatically acyclic. Requiring this tree choice to
commute with relabeling is possible on the isomorphism class of T **if and only if
Aut(T) fixes a vertex**.

**Proof.** An equivariant choice is an Aut(T)-invariant tree. Iterated leaf
pruning leaves a center consisting of a vertex or an edge. No tournament
automorphism can interchange the endpoints of that edge, so in either case the
group fixes a vertex. Conversely the full star at a fixed vertex is invariant;
transport it along isomorphisms, independently of the isomorphism used.
In particular a nontrivial vertex-transitive tournament has no equivariantly
selected lock tree. This includes cyclic tournaments at every odd size, not
just the highly symmetric Paley controls. Picking a lexicographically least
canonical labeled tournament and dropping its label is not a way around this:
it yields a type of marked tree, not an invariant chosen tree on T.

**Universal rooted repair.** Lock the actual star at the marked root r and
write L for r's inneighbors and R for its outneighbors. Its poset is the ordinal
sum of antichain L, singleton r, and antichain R. Additional locks forced on the
closure face are exactly the |L||R| arrows L→R; an arbitrary rooted tournament
fits the whole star cube, **not** necessarily its closure face. Rather than
require a balanced root to exist, keep the full marked root cover and
rank its charts by |L||R|: the most balanced available root(s) minimize the
number of free bits on the closure face. The layered degree intervals on that
face are disjoint. If a=|L| and b=|R|, degrees in L are ≥b+1, the root has
degree b, and degrees in R are ≤b−1. Therefore forgetting the root on this
face loses no information within a fixed split (a,b), even when its layers
are reducible. In general the union of all rooted-star charts before imposing
closure still represents every tournament.

If U(k) counts all tournament classes (U(0)=1) and S(k) the self-converse
classes, then the split-(a,b) closure chart up to frame relabeling contains
U(a)U(b) boards; its incomparable-pair flip fixes S(a)S(b) boards in that
quotient and gives (U(a)U(b)+S(a)S(b))/2 folded vertices. Before quotienting,
there are a!b! blue endpoints in the distinct-endpoint convention except
at trivial widths where the partner is the identity. They form one blue
endpoint orbit. The Hamilton count is H(T[L])H(T[R]) because every Hamilton
path must visit the ordered layers without returning to an earlier one.
Thus balance buys fewer bits, not a new additive inverse for the spectrum.
For arbitrary tournaments the rooted/unrooted reweighting is also exact:
a tournament with automorphism group G contributes one rooted class for
each G-orbit O on its vertices, and that rooted class gets weight |O|/n
if the intended total is one per unrooted class.

## 2. Compute exactly which partner lines collapse

Fix the poset P; let E be its unordered incomparable pairs. The closure
cube X fixes all comparable arrows and has |E| free bits. Let G be the
poset automorphism group; it is also the group preserving its directed
Hasse diagram. Kappa reverses all E and commutes with G. Its two-transitive-
endpoint tag is the round-zero *partner-blue*, not the original axis-blue.

For g in G, decompose E into g-orbits. For an orbit of length L let sigma
be +1 if g^L preserves the chosen endpoints of a representative and −1 if
it swaps them; this sign is independent of conventions. Ordinary fixed
boards for g exist iff every orbit has sigma=+1, and twisted fixed boards
for kappa g exist iff every orbit has sigma=(-1)^L. Whenever consistent,
the contribution is 2^(number of orbits). Proof: choose the first bit in
each orbit and propagate, multiplying by the endpoint sign and, in the
twisted case, by −1 at every step. Closing a loop gives the stated check.
Consequently
~~~
number of marked board orbits  = avg_g |Fix(g)|
number of collapsed kappa lines = avg_g |Fix(kappa g)|   (one per fixed board orbit)
~~~
The second formula follows because an orbit stable under kappa contributes
exactly |G| pairs (x,g) with kappa gx=x; any unstable orbit contributes zero.
Here an identity partner is counted once, not as a distinct-edge loop.
Before the closure restrictions the same calculation works on all unlocked
pairs, using Aut(the directed lock frame) and twisting only incomparable
bits; replace L by the number of twisted coordinates in that orbit.

A swapped unordered pair orbit occurs precisely for antipodes in a
single even vertex cycle of g. Every other unordered pair orbit has
its ordinary symmetry sign. Thus the twist test is a concrete obstruction
from vertex-cycle data, not just a bound from the number of symmetric cells.
In a rigid frame with at least one incomparable pair not one line collapses.
Collapse need not be blue: the size-seven alternating path gives 256 collapsed
partner lines, just one of them blue. These are marked-frame results; dropping
the chart can identify additional boards and is not justified by the formula.

**Adaptive parity switch.** In an alternating directed path frame on n≥4
vertices the closure adds no arcs; write m=(n−1)(n−2)/2. For even n the path
reversal does not preserve its orientation, the frame is rigid, and none
collapse. For odd n=2k+1 the reversal preserves the frame. Its k antipodal
unordered pairs are all unlocked (they have positive even separation).
They are swapped singletons, hence all pass the twisted test but obstruct
ordinary fixedness. The other free orbits have length two and positive
sign. Thus the marked cube has 2^(m−1) vertices after frame relabeling,
with exactly 2^((m+k)/2−1) fixed by the partner. This explains the jump
from zero at size six to 256 at seven without graph canonicalization.

## 3. A modular layout whose tags retain their meaning

Use an odd modulus N=n for odd n, and N=n+1 with one dummy vertex for even n.
Place a pair {a,b} at row r=(a+b)/2 in Z/N and shell d=±(b−a), choosing
1≤d≤(N−1)/2. Recover it as {r−d/2,r+d/2}; no field assumption is needed.
An entire row is a near-perfect matching before dropping dummy incidents.
A root star is the union of the two slopes d=±2(r−root), so star locations
are predicted without inspecting a single arc. An underlying span path
v_i=s+iu with unit u occupies one difference shell except the seam; use
any actual directions in that path. If gcd(u,N)>1 the shell stays within
cosets and no assignment of directions can give a spanning path on the
full N sites. Prime moduli admit every nonzero stride; composite levels
can keep the residue-class split as a real obstruction rather than
force one geometry at all sizes. The dummy method still gives a bijective
pair table for even n; after deletion a modular cycle can be used as a
spanning path when cutting at the dummy.

To draw a triangle, sort unlocked cells by (midpoint, shell), remove the
dummy and tree locks, then fill left-justified rows of lengths n−2,…,1.
Keep a cell's modular coordinate and its comparable/incomparable tag; do
not interpret compact geometric neighbors as new arithmetic relations.
The tree guarantees the exact triangular cardinality. In the uncompressed
table a reflection x↦c−x sends (r,d)↦(c−r,d); a translation moves only r;
dilation by a unit acts by multiplication on r and on the unsigned shell.
The third modular view, product, loses information at composite N:
(r,ab) reconstructs via d²=4(r²−ab) only up to actual square roots modulo N.
Thus division by two persists from size to size, unique square roots up
to sign do not. This extends the earlier
[modular frame-switch notes](../tournament_frame_switch_modular_tiles_20261130/).

## 4. What the historical and speedrun analogies actually buy

The [score permutohedron](../../../session211/score-permutohedron/PROOF.md)
has an exact slice analogue: on the closure face, the score image convex
hull is a translation of the graphical zonotope of the incomparability
graph, i.e. the sum of [e_a,e_b] over free pairs. The partner is central
reflection of that zonotope. A score point is a vertex iff its free
orientation is acyclic: a generic ordering functional uniquely chooses
one endpoint of each segment; conversely topologically order any acyclic
free orientation and expose its point. But acyclic *free* orientations
may still cycle against locked comparabilities. The transitive endpoints
are exactly those chambers lasting after intersecting with the order
polytope inequalities x_a<x_b for a<b in P. This recovers the order-volume
idea in the [March staircase reflection](../../../07-reflections/heap-tournament-tableau-triangle.md)
without viewing a cyclic tournament as a poset: each directed Hamilton
path selects a permutation chamber of volume 1/n! in the unit cube,
and its path-count volume is a union of chambers, not the order polytope
of the cyclic tournament.

The [Big O matrix board](https://bigospeedrun.com/matrix-multiplication)
explicitly costs division-free arithmetic operations over C. For an
acyclic lock adjacency A, positive entries of (I+A)^(n−1) are the exact
reflexive closure, so fast arithmetic multiplication is one way to
prepare its numeric reachability data, with O(log n) matrix products;
the subsequent zero tests and explicit cell output are separate.
For a tree frame all the reachability lists can instead be built by
traversing from every vertex in O(n²) time, optimal for explicitly
writing n² flags. Neither algorithm computes an unmarked isomorphism
quotient or enumerates Hamilton path counts. The adaptive method is to
pick the structural specialization first rather than apply the best
generic exponent to every frame. The [Subset Sum board](https://bigospeedrun.com/subset-sum)
is decision, not the exact distribution of Round 1.

Replay: 25 frames through order seven, direct signed board orbit enumeration
against the two Burnside sums, and the modular layouts through order 128.
See [round2.js](round2.js) and [round2-receipt.txt](round2-receipt.txt).
