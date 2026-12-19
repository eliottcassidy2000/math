# Counting the minimum-index adapted sublattices

The [priority-flag repair formula](https://github.com/eliottcassidy2000/math/blob/86d24c918e8a1517df113113f99018bf3fe98e3f/research/erdos-absolute-shtuka-priority-flag-integral-repair-chain-rule.md) prices the determinant and constructs an optimum. The choice of lifts need not be unique. Here is an exact count of *distinct* optimum sublattices, not of adapted bases.

Let Λ be a lattice over a DVR with finite residue field, or over Z. Assume the finite named flags split jointly over the fraction field. Joint membership types form a finite poset, ordered by deeper coordinatewise membership. Write V_a for the intersection step at type a and W_a for the sum of strictly deeper intersection steps. Let r_a=dim(V_a/W_a), and retain occupied types with r_a>0. For each occupied a let δ_a be the minimum splitting index of Λ∩W_a for the restricted flags (empty deeper part has index 1). Indices are actual cardinalities.

Then the number of distinct minimum-index adapted sublattices of Λ is
```
product_(a occupied) δ_a^(r_a).
```
All δ_a are ordinary repair indices on known rational subspaces, so they can be computed by the same index formula. The counting formula is independent of the selected topological order.

## Proof

Process occupied types deepest first, in any linear extension. In the saturated quotient (Λ∩V_a)/(Λ∩W_a) fix a named basis once and for all. At minimum index, the exact-membership columns project onto the *whole* of this lattice: otherwise the determinant factor at this type is strictly larger than its optimal contribution, and no other type can compensate. Choose any lifts of this fixed basis in Λ∩V_a. The usual triangular determinant argument proves that the resulting lattice is optimum, irrespective of lift choices.

Now the already selected columns with types strictly deeper than a generate the final sublattice S_{>a}=S∩W_a. In fact, in any adapted basis the sum of any collection of flag intersections is spanned by the basis vectors belonging to at least one of those intersections. Also S_{>a} itself is optimum for Λ∩W_a: for every strictly deeper type b its chosen generators project onto the same whole saturated membership quotient as in the global argument. The intersections and deeper sums for b are unchanged upon restricting to W_a. Thus [Λ∩W_a:S_{>a}]=δ_a, no matter which earlier lifts were chosen.

Two lifts of a given projected basis vector differ by an element of Λ∩W_a. For fixed previous choices, they produce the same sublattice precisely when their difference is in S_{>a}. In one direction subtract the columns; in the other, the claimed equality would force the difference into S∩W_a=S_{>a}. Distinct choices at a therefore give δ_a independent cosets for each of r_a basis vectors. They cannot collapse after later choices: the final lattice restricted to V_a is generated exactly by the columns at a and its strictly deeper types. Multiplying gives the count. Choosing different bases for the quotients just reparametrizes the same lattices.

## Example

Take Λ=R³ and two named one-step flags consisting of the lines K e₁ and K(e₁+π^t e₂), with t>0. The leading two primitive generators span a plane sublattice of index q^t, where q is the residue-field size. The unmarked rank-one type has that plane as its deeper sum. Its free lift is e₃ plus any element of the plane lattice, with two lifts equivalent precisely modulo the two selected line generators. There are exactly q^t optimal sublattices, each of index q^t. In contrast, if the third coordinate line is also named as a third flag, every type is a named line of depth with no further occupied type above it: the same minimum index q^t has a unique optimum. Thus even the minimum index does not determine the number of optimal repairs. This is ordinary lattice splitting, not a Frobenius-equivariant count.
