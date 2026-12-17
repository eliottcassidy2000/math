# Selective surface winding: exact prime-power cover tests and a parity obstruction

[The all-period two-sheet theorem](https://github.com/eliottcassidy2000/math/blob/48387b86ea905a07a4952dcec6ccd5ac8b6337ec/research/surface-winding-fault-distance-two-sheet-cover-certificates.md) uses primitivity of a simple loop's full homology class. For a **named linear combination of periods**, its projected coordinate need not be primitive. The following gives the correct replacement, including the dependence on the coefficient group.

Let G be the cellularly embedded dual graph on a connected closed orientable surface. Give each edge its nonnegative read cost. A closed primal difference is an abelian-group-valued circulation on G. Fix integral forms α_1,…,α_k on the integral homology of the surface. We want their values on that circulation, not necessarily all its periods. Choose antisymmetric edge labels in Z^k realizing the indicated signed sums on closed walks.

For a nontrivial abelian coefficient group A write e for the least positive integer annihilating A, or e=0 if there is none. Then the exact ambiguity distance is:

* If e>0, build a cyclic cover for each coordinate i and each exact prime power p^a||e, with edge increment α_i modulo p^a. Minimize the distance from (v,0) to (v,b≠0) over all original vertices v and these covers.
* If e=0, for each coordinate let M_i be any proven upper bound on the absolute integral value on a simple directed dual cycle. Use any modulus m_i>M_i, m_i≥2. The same search over these k covers is exact. An easy bound is the sum of absolute edge labels for that coordinate.

Use +∞ if there is no path of the specified kind. In particular a single parity cover per coordinate can be insufficient even when the ambient homology is primitive. For wrong values and visible erasures the correction rule remains the usual distance condition: on retained unit-cost edges, t errors and s erasures are correctable exactly if 2t+s<distance.

## Proof

For integer b, scalar multiplication by b on A is identically zero exactly if e>0 and e divides b (when e=0, only b=0). This follows because the annihilator is an ideal of Z. A simple cycle C is therefore capable of a nonzero target change iff at least one integer α_i(C) does not annihilate A. If it can, choose a single coefficient a∈A with α_i(C)a≠0 and circulate it around C. This gives a witnessing difference of its cost.

Conversely decompose any circulation into fundamental cycles of a spanning forest **of its support**, assigning each off-forest edge's coefficient to its cycle with the matching sign. This decomposition uses no division and holds over every abelian group. If every simple cycle in the support has all projected scalars in the annihilator, the target is unchanged. If some target changes, one fundamental simple cycle is eligible and has cost at most that of the original support. Thus minimizing ambiguity costs is exactly minimizing eligible simple-cycle costs. For finite exponent, CRT detects a projected scalar not divisible by e using at least one prime power. For e=0, reducing modulo m_i>M_i detects every nonzero projected value of a simple cycle. Conversely any closed walk with a nonzero sheet displacement decomposes into simple cycles, at least one with a nonzero displacement; its cost is no more than the walk. These two directions prove that the cover search gives precisely the eligible minimum.

In the unit/binary weighted case, a 0–1 BFS starting at (v,0) in a q-sheet cover costs O(q(V+E)). Testing all v and all requested covers costs O(V(V+E)Σq) without forming a product cover. The sheet displacement names the particular projected period responsible for failure.

## Minimal torus example

Use the cellular dual graph with one vertex and two loop edges a,b giving a homology basis of a torus. Read b only, and ask for the scalar whose coefficients are α(a)=2, α(b)=1. In the group Z/4 the true distance is zero: put coefficient 1 on the unread a loop and change the requested value by 2. A double cover of this same scalar would report distance one, because the unread a loop stays on its sheet. For Z/2 distance one really is correct, as multiplication by 2 vanishes; for integer coefficients distance zero is again correct. This is not a contradiction to the two-sheet theorem for recovering *both* periods, where the unread loop is primitive and is detected by another coordinate.

This is the marked-observer distinction from the [clean complement-genus criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/5fb7d7cf059271f853dc322e53cfc866ba92a35f/abstract-concepts/surface-observer-recovery-from-complement-genus-and-gluing-cycles.md): retain the requested linear maps, not merely the rank of all periods. It is a finite topological and coding statement, not the construction of an arithmetic surface.
