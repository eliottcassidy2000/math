# The sevenfold Chan–Pak lane has an optimal 24-state perfect carrier

The [eight-state exterior action](horned_exterior_minimal_tournament_state_orbit_20261213.md) is the unconstrained board optimum. It uses the Paley7 stabilizer of order 21, which forces 21 to divide the Hamiltonian path total. Now constrain the board to the actual Chan–Pak prime lanes. For prime p≥11 the sharp answer is **24 upper states if the 7p-board has a nontrivial symmetry, 60 if it is rigid**, and **60 lower states on any p-board**. In the 24-state case, the same group gives a 168-state lower cover, with seven lower states above every upper state and an equivariant bijection of the marked Hamiltonian path sets.

## Stabilizers and lower bounds

An automorphism is free on ordered Hamiltonian paths. If a prime r≥5 divides the automorphism group, one of its r-orbits induces a regular tournament and the [orbit bound](../session196/symmetry/PROOF.md) gives H≥r(r²+11)/12. Thus:
* If H=p, a nonidentity automorphism would have order divisible by p, violating the bound.
* If H=7p and p≥11, that same bound exceeds 7p. So the only possible group orders are 1 and 7.

Suppose a perfect group of relabelings has finite nontrivial image P. Its order is divisible by four: odd order is excluded by the odd-order theorem, and an involution in a group of order 2 mod 4 would have odd sign in the regular action, impossible in a perfect group. A trivial board stabilizer gives |P| states, at least 60, with A₅ attaining 60. Such an action is available on any five selected labels.

If the stabilizer has order seven, then an orbit of fewer than 24 states would mean |P| is one of 28,56,84,112,140. The orders 28,56,112 are solvable by Burnside's theorem. For orders 84 and 140 the Sylow 7 subgroup is normal (the number of Sylow 7 subgroups is 1 mod 7 and divides 12 or 20), and the quotient of order 12 or 20 is solvable, so the same conclusion follows. Thus at least 24 states are required.

Conversely, for *any* 7p-board with a rotation of order seven, label each moving orbit by the seven nonzero vectors of F₂³ so that multiplication by a fixed primitive element gives the chosen generator on every orbit. Apply GL(3,2) diagonally to all moving orbits, fixing the other vertices. Its order is 168, and the stabilizer of this board is exactly its cyclic group of order seven. Thus its board orbit has exactly 24 states. The exterior can supply this perfect action by the commutator construction in the [eight-state theorem](horned_exterior_minimal_tournament_state_orbit_20261213.md). The argument is independent of the number of moving orbits. It describes the minimum for each actual board; it does not assert that every prime has an upper witness.

Geometrically, on the original seven labels the choice is visible already: mark one of the three difference cycles up to sign in a Paley link, then reverse its seven arcs. This takes {1,2,4} to a carousel choice, e.g. {1,2,3}. The stabilizer drops from 21 to 7, so the 8×3 refined states give 24 distinct carousel relabelings. They cannot collide after erasing the mark: the actual carousel automorphism group is C₇, and the equivariant map between the two transitive 24-element sets is then bijective. To see the automorphism group directly, fix 0: both its in-neighbor set and its out-neighbor set are transitive triples, so the entire point stabilizer is trivial. See the independent [projective mark description](https://github.com/eliottcassidy2000/abstract-structures/commit/c53463abe9d5f0cd4bddeaa4768ecbe64eba73e0).

## A literal seven-to-one cover of boards and a one-to-one cover of paths

Assume an actual pair of witnesses L,U with H(L)=p and H(U)=7p and Aut(U)=C₇. For example use [p=593, 827 or 8069](hadamard_chanpak_eight_state_sevenfold_20261213.md). If needed add transitive padding to L so it has at least seven labels; this does not change its count. Use G=GL(3,2) on seven selected lower labels and the diagonal action above on U. The lower orbit is G (rigidity), the upper orbit is G/C₇, so the natural equivariant map sends seven lower boards to each upper board.

Let A be the p Hamilton paths of the fixed lower base board. Let B be the paths of the fixed upper base board in which the first vertex encountered in one specified moving seven-orbit is a prescribed label. Every cyclic orbit of paths contains exactly one such path, so |B|=p. Choose a bijection f:A→B (both may be lexicographically ranked). On decorated states send
```
(lower board gL, path gα)  ↦  (upper board gU, path g f(α)).
```
This is well-defined since g is unique on the lower board. A path at the upper image recovers the unique coset element whose pullback hits the prescribed first-contact mark; then f⁻¹ recovers the lower path. It is an exact G-equivariant bijection over the board projection. Thus the 7 multiplying the ordinary path count is absorbed by the 7-to-1 drop in the number of relabeling states, and both decorated sets have 168p elements.

The bijection does not construct an unknown p-board. It identifies the right kind of *marked* sevenfold correspondence once both boards are physical. The open step is choosing them at an arbitrary prime; a bare quotient of a Paley or carousel count does not provide the missing board.

Small Sylow replay:
```js
const quotientOrders=[28,56,84,112,140];
console.log(quotientOrders.map(g=>[g,Array.from({length:g/7},(_,i)=>i+1).filter(v=>g/7%v===0&&v%7===1)]));

```
