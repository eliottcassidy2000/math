# A continuum of intrinsic Rule 30 carriers, with prescribed exterior rotations

2026-12-12. The [unmarked first-order Rule 30 carrier with all finite odd-start Collatz parity words](https://github.com/eliottcassidy2000/math/blob/c6df39c124f0fd96e5ce5fc2b803028523fe2404/05-knowledge/results/euclid_rule30_universal_carrier_first_order_core_20261212.md) can be made **pointwise first-order definable**, not merely rigid. More generally, one can prescribe any finite or countable number of independent exterior \(C_3\) rotations. And one can encode an arbitrary subset of the natural numbers into the first-order theory of the limit, without altering its physical core or the parity-sweep guarantees. The tower still gives one strongly connected board per odd order by adding exactly two vertices at each step.

## Close a temporary triangle without changing any old arc

Use the following 5-vertex tournament \(Q\), with rows listing outneighbors:
\[
 0:\{1,4\},\quad 1:\{2\},\quad 2:\{0\},\quad
 3:\{0,1,2\},\quad 4:\{1,2,3\}.
\]
Vertices \(0,1,2\) are a directed triangle. The spanning cycle \(0,4,3,1,2,0\) shows strong connectivity. Degrees are \(2,1,1,3,3\). Each two-point degree class is ordered by its directed edge, so all five vertices are fixed by every automorphism. This tournament is also prime: distinguishing-closure from each pair reaches the full set. For pairs \(01,02,03,04,12,13,14,23,24,34\), the numbers of simultaneous enlargement rounds are \(2,2,2,2,3,2,3,3,1,3\), respectively, directly from the five displayed rows.

If any exterior selector child is a directed triangle, expand it to \(Q\) with uniform exterior contacts by adding two vertices inside that module. Do this **after** its parity sweep, so none of the counts in that sweep is changed. When the selector child is the transitive triple it is already rigid and needs no completion. A subsequent sweep begins with its new mod-four selector as usual; no congruence on the intermediate repair stage is required. At most two repairs per campaign suffice.

Refine the five-child test of the preceding construction by requiring **exactly one nonsingleton child**, not just five children. The physical separator has that test once the first physical row is present. The exterior \(Q\) has five singleton children and does not pass. Every such test in the physical cone itself lies inside the intended separator. The inclusion-maximal successful pair closure therefore still recognizes the physical module by one parameter-free formula at every later finite stage and in the limit.

## Prescribe infinite symmetry and encode an arbitrary set of campaign indices

At the start of every campaign use the newest, fresh wrapper and thicken the same distinguished sentinel into a directed triangle. This is a dedicated exterior layer, independent of the two later selector layers. For an arbitrary set \(S\) of campaign indices, leave that triangle uncompleted exactly when the index belongs to \(S\); otherwise complete it to \(Q\) immediately. Add a fresh wrapper before performing the first parity selector. Complete both actual selectors after their respective sweeps if needed. Within the resulting limit the only cyclic-triple exterior children are thus the dedicated ones corresponding to \(S\).

Completions add **vertices, not wrapper layers**. At bit depth \(b\) each of the two sweeps uses its fixed \(b+2^{b-2}-1\) ordinary wrappers, and each campaign adds a fixed one more wrapper between the dedicated layer and the selector. So the layer indices of the dedicated sentinels are predetermined, independent of \(S\) and of all residue-selector outcomes. The repairs add only a constant number of \(+2\) steps per campaign and keep the same lower-order overhead in the sweep budget.

The recovered separator has an intrinsic chain of outer wrappers of order type \(\omega\), and each indexed layer is first-order definable by the number of earlier layers. Its two exterior children are distinguished by their direction to the inner child. Hence the limit can read whether the dedicated child at any fixed index is a triangle or \(Q\) in first-order logic. Different sets \(S\) yield different complete first-order theories, in particular a continuum of nonisomorphic limits. The physical core is literally the same fold in all of them.

The automorphism group is \(\prod_{i\in S}C_3\), with no other action. For \(S=\varnothing\), every exterior vertex is individually first-order definable: its layer and side are definable, and the finite child diagram is rigid. All physical vertices were already individually definable. For general \(S\), a remaining directed triangle is one definable three-element orbit. Consequently every elementary self-embedding, in every variant, must be an automorphism: it fixes the definable singletons and permutes, rather than omits part of, each definable finite orbit.

None of the constructions imposes arbitrary infinite parity on a single positive integer, nor does it change the physical Rule 30 orbit. The prescribed freedom concerns the completed exterior structure and its finite-prefix count readout.
