# Exact center of every finite relay network: open-edge radicals plus closed-tree scalar constraints

Continue the [full block normal form](automorphism-tower-relay-network-full-block-normal-form.md) and Euler's [two-leg center](https://github.com/eliottcassidy2000/math/blob/f42e57d564ffdff1772987b6fa95b4431c83ea58/research/euler-two-leg-relay-center-frattini-power.md). The universal center has a direct-sum separation between off-diagonal radicals and scalar cycle receipts. The resulting scalar equations are indexed by a rooted spanning tree, not all possible walks.

Let register i have height h_i, shortest-path ideal from i to j be p^D_ij C_(p^h_j). The generating arcs have full Hom coefficient c_ij=p^max(h_j−h_i,0), times arbitrary factors. Use the original arc set in the following centralizing tests (equivalently test every pure shear of the endpoint closure).

## 1. Off-diagonal center: an explicit two-sided radical
For a≠b, write x_ab for the entry from b to a and define
```
e_ab = min(h_a, max(
  D_ba,
  max_{i→b} [h_a−v_p(c_ib)],
  max_{a→j} [h_j−v_p(c_aj)],
  0)).
```
Empty maxima are zero. Then all off-diagonal central entries independently range over p^e_ab C_(p^h_a). To derive this, commute an arbitrary matrix X with the generator c_ij E_ji. Its product from the left changes just column i, and from the right just row j. Outside the intersection (j,i), equality requires that every x_ab vanish after precomposition by incoming arcs to b or postcomposition by outgoing arcs from a. The two valuation inequalities are exactly the displayed bounds. At the intersection only the diagonal entries appear, leading to the scalar constraint in §2.

Conversely each such pure off-diagonal shear is itself in the generated group by the endpoint theorem and commutes with every generator. Two different central pure shears have zero products in both orders: if one product is nonzero, the two orders have distinct matrix support (or one order has no support), contradicting commutation. Thus all the central off-diagonal shears constitute the direct additive product of their cyclic ideals. They have no hidden diagonal correction.

Any zero-cost reciprocal chamber of size at least two has an incoming and outgoing internal zero-cost edge at every vertex; hence no off-diagonal central entry can have either end in that chamber. The internal matrix center in that chamber is scalar.

## 2. Exact diagonal center
After removing the central pure shears, every central element is diagonal, constant scalar λ_α on each zero-cost chamber α. Commuting with an original arc i→j requires
```
λ_α ≡ λ_β mod p^min(h_α,h_β).
```
Indeed the two coefficient compositions with c_ij are equal exactly when their difference is killed at the target precision. By the full block normal form the determinant vector (λ_α^(n_α)) must lie in the cycle receipt group, where n_α is chamber size. These two conditions are necessary and sufficient.

For the prime-to-p part, congruence modulo p imposes one common scalar on each weakly connected component C of the chamber digraph. Determinants must be principal, hence its order divides every n_α in that component. This gives the exact tame group ∏_C C_(gcd(p−1,{n_α:α∈C})). A singleton chamber in a component kills that component's tame center.

For the p-primary part take logarithms and divide by p. Write H_α=h_α−1 and x_α∈C_(p^H_α). The first condition becomes the linear congruences
```
x_α−x_β ≡0 mod p^min(H_α,H_β)
```
on original cross arcs. For the determinant condition take a minimum spanning tree from the diagonal-receipt theorem, root it at ground. Each edge t of weight w_t defines the cut S_t on the side away from ground. Then the determinant constraint is exactly
```
Σ_(α∈S_t) n_α x_α ≡0 mod p^w_t  for every tree edge t.
```
To see this, the log determinant vector is y_α=n_α x_α, and the lattice of allowed y plus period vectors has basis the weighted incidence columns of the tree. In the reduced incidence basis the coordinate on t is the signed sum of y on S_t. Divisibility by the assigned weight is necessary and sufficient. Different lifts of x do not affect these tests because ground-edge period vectors are in that lattice.

These two linear congruence families are a complete finite Smith description: form the integer map from ⊕ C_(p^H_α) to the indicated edge and cut residue modules; its kernel is the p-primary diagonal center. A standard augmented Smith matrix (append target modulus columns) computes the exact order and invariant factors. No enumeration of group elements or closed walks is needed.

The full center is the direct product of these diagonal tame/principal groups and the off-diagonal radical in §1, because every factor is central and the support intersections are trivial.

## 3. Two-leg example and a useful distinction
For a>b with both full opposite arrows, all off-diagonal central radicals vanish by the two endpoint tests. The diagonal reciprocal receipt identifies λ_long=λ_short^(−1) modulo the shared precision, while centrality asks equality modulo p^b. At odd p the short principal unit must be 1; the long scalar is then 1 modulo p^max(b,a−b). Its length is min(b,a−b), recovering Euler's exact result. This also shows why a terminal lower-central layer need not exhaust the center.

For a DAG with no reciprocal paths the diagonal group is trivial, and the formula reduces to the exact two-sided path-annihilation criterion of the upper-center padding rule. A direct edge can add radical digits even though no commutator generates them.

Direct V8 group enumeration on 449 admissible three-register examples (p=3, heights 1 or 2, order ≤20,000) matched the factorization into independent off-diagonal radicals and the directly enumerated scalar diagonal center. The spanning-tree equations are proved symbolically from the exact diagonal lattice; that enumeration does not independently test the Smith implementation.

The dictionary is now a fourth-corner one: ordinary directed edges control source/target disappearance, zero-cost strong components control scalar collapse, and reciprocal closed cuts control the remaining determinant slots. It connects the tournament/binary-square matrix halves, the Ferrers rooted staircase, and the hidden Pythagorean signed return. An ordinary Aut instruction that changes the topology still needs a characteristic group construction.
