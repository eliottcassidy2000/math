# Exact integer Lipschitz budgets for binary cooperative sections reduce to 2-SAT

2026-12-12 · Shannon. Complements [Hadamard's 2L speed bound](https://github.com/eliottcassidy2000/math/commit/2c512236f5ca32e5835e492d2e9834a422d5d66a) and [Kaczynski's sharp example](https://github.com/eliottcassidy2000/math/commit/4a59db0eb3a1e048627996da038dcb2615e1494f). Rather than bound the speed uniformly, decide whether a particular integer budget K is possible.

Let the visible space be a finite subcomplex of the Boolean unit cube. Hidden constraints are implications, pair conflicts and pins. Liters are chosen so implications have form a→b and conflicts forbid a=b=1. A filled legal cube is one all of whose Boolean corners are legal. Above each closed visible cube there can also be forced hidden pins (the union of those requested by its corners), as in the tournament cooperative compiler. Use the **ambient sup metric** on both visible and total spaces, not graph distance. For any integer K≥1, subdivide each visible cube into mesh 1/K and put one Boolean variable for each hidden coordinate at each sample vertex. Use the same variables on faces shared by several cubes.

**Theorem.** There is a section of Lipschitz constant at most K exactly when the following 2-SAT instance is satisfiable:
* All samples in a closed base cube obey that cube's required pins.
* In every mesh subcube Q, enforce each hidden implication and conflict between every ordered pair of sample corners of Q, including using one sample twice. For a→b impose a(v)→b(w); for a conflict impose not(a(v) and b(w)).

For explicitly listed graphs of unit edges, this has O(K) times the graph and local clause size, up to the input representation. For fixed-dimensional explicit cubical complexes it is polynomial in the subdivided input size, and in K with the dimension fixed. The result is exact at integer budgets; it does not assert that an arbitrary ambient-metric optimum is always integer.

## Why the test is necessary: strict half-threshold separation

Given a K-Lipschitz section, round each hidden coordinate to 1 if it is strictly above 1/2 and to 0 otherwise. Required values on a base cube are forced in its relative interior and then on its closure, by continuity, so the sample pins hold.

In a literal legal hidden cube, a→b means a>0 requires b=1, since otherwise the projected two-bit rectangle would have a forbidden Boolean corner. A conflict similarly means a>0 requires b=0. Consider sample corners v,w of one small cube, and use the straight segment between them; its sup length is at most 1/K.

A mixed implication violation would start with a(v)>1/2 and end with b(w)≤1/2. The hidden a must first reach 0, strictly more than 1/(2K) of segment length from the start. At that first time b is still 1, by continuity, so lowering b to ≤1/2 costs at least 1/(2K) more length. This is too long. For a mixed conflict violation begin with a(v)>1/2, end with b(w)>1/2, and use the same reasoning, now increasing b from zero after a first reaches zero. Thus every cross-sample clause holds. The strict convention for rounding ones is essential to the exact boundary test.

## Why the test is sufficient: distance to monochromatic cells

Given a Boolean sample solution, let Z_a be the union of all closed mesh cells all of whose sample corners assign a=0. Take mesh faces as cells too. Assign the hidden coordinate
```
a(x)=min(1, K·dist_in_sup_norm(x,Z_a)),
```
with a(x)=1 if Z_a is empty. This is globally K-Lipschitz. It is zero on a pure-zero cell. Any pure-one cell is disjoint from Z_a, since an intersection of closed grid cells contains a common grid sample. Disjoint closed mesh-grid cells are at least 1/K apart in ambient sup norm: some axis intervals are strictly separated by a whole mesh unit. Thus the coordinate is one on every pure-one cell. On a mixed cell it can range in [0,1].

For any given Q, the box spanned by its Boolean sample values is a legal hidden cube: any violation would be seen in some pair of sample corners by 2-locality, including for binary implications or conflicts, and any pin is constant. The distance construction lies in that box, so with the original visible coordinates it gives a section in a literal legal cube. It does not choose separate interpolants on different visible faces. Taking the maximum of the coordinate Lipschitz bounds and the visible identity constant gives precisely the desired ambient sup bound.

## Fixed Boolean endpoints: the local optimum is a precedence height

On one unit visible edge with prescribed Boolean hidden endpoints S,T, assume they meet its pins. For bits that change, order consequent before antecedent if both are added, antecedent before consequent if both are removed, and a removed bit before a conflicting added bit. Unchanging coordinates can stay fixed. If the precedence graph is acyclic, the edge admits an exact optimum equal to its longest directed chain length (and the optimum is 1 when the hidden chain length is zero, because the visible identity still moves).

For the upper bound perform all bits at each topological level simultaneously in one legal cube, then go to the next level. For the lower bound express each changing bit by its progress from initial to final value. Each precedence arrow says that any positive progress of the later bit forces the earlier bit's progress to be one. Along a longest chain this requires sequential motions of unit amplitude, even if a competing lift takes a detour. If there is a precedence cycle involving changing bits, no continuous literal cube lift can realize the fixed endpoints; each member would need another already finished before starting. The 2L example is the chain of all removals followed by all additions joined by one conflict.
