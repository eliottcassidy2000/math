# Complete integral lifting criterion for relay field quotients, p≥5

The [block relay theorem](shannon-relay-network-zero-cost-component-full-order.md) gives Q/O_p(Q)=∏_α SL_(m_α)(F_p), where α are reciprocal zero-cost components, m_α their sizes and h_α their heights. [Littlewood's lifting obstruction](littlewood-relay-reductive-shadow-lifting-obstruction.md) excludes sections when a thick matrix component has only round trips of cost at least two. Here **every cost-one round trip is also handled**.

**Theorem.** For p≥5, the quotient map Q→Q/O_p(Q) splits if and only if every nonsingleton zero-cost component has height one. Singleton heights are unrestricted. This concerns the actual full integral relay group, not only its abstract determinant quotient.

Sufficiency is immediate: each height-one component has its actual internal SL_m(F_p), and those distinct diagonal components commute independently. Their product gives the section.

## 1. A cocycle lemma for a single field component
Let H=SL_m(F_p), m≥2. The first cohomology H¹(H,M) vanishes for the natural module, its dual, and any trivial module. For trivial modules H is perfect: the elementary matrices generate H and each root subgroup is in the commutator subgroup, using a diagonal scalar with nontrivial root action (p≥5).

For even m, central −I acts by −1 on the natural and dual modules, so comparing cocycles on commuting elements makes every cocycle principal. For odd m≥3 restrict a cocycle to the diagonal determinant-one torus. Its order is prime to p, so averaging subtracts a principal cocycle and makes it vanish on the whole torus. For each elementary root subgroup t_ij(x), its centralizing subtorus has t_i=t_j. The fixed spaces of that subtorus on the natural and dual modules are zero: in dimension three use diag(t,t,t^−2) in the appropriate order, with t²≠1. In higher dimension the determinant constraint likewise permits varying each coordinate away from 1 (choose other coordinates to balance the product). Since the cocycle vanishes on that subtorus, its value on the commuting t_ij(x) must be fixed by it. Thus the root values vanish, and the elementary generators give the result.

## 2. Simultaneously normalize all zero-cost cross-entries mod p

Suppose a section exists, and restrict it to one factor H=SL_(m_α)(F_p) whose component has h_α≥2,m_α≥2. View the relay group mod p via a topological order of zero-cost components; its reduction is upper or lower block triangular. Retain the actual diagonal component matrices and all off-diagonal slots with endpoint cost zero. The radical U of strict zero-cost block matrices is unitriangular, with pure entries independently available from integral relays. Its semidirect group with the field diagonal factors is exactly the mod-p image (the positive-cost slots vanish and the diagonal reductions are full SL).

The reduced section of H lies in U⋊H, with H acting naturally on its own coordinate block and trivially on every other one. Filter U by the difference of the component indices in a topological order: U_d consists of entries at least d steps off the block diagonal. This is an H-invariant central filtration with [U_a,U_b]⊂U_(a+b); each layer is an additive direct sum of allowed block matrix modules. As H-modules every such off-diagonal block is a direct sum of natural copies, dual copies, or trivial copies, because at most one of its two endpoints is the marked component. By the lemma, H¹(H,U_d/U_(d+1))=0 for each d.

The section cocycle can therefore be removed by induction through the layers: once its values lie in U_d, modulo U_(d+1) it is an ordinary additive cocycle, so conjugate by a lift in U_d to remove that layer. Finitely many layers give a simultaneous U-conjugacy taking the reduced section to the standard diagonal H. Lift the conjugating element to Q using the actual pure endpoint shears. After this conjugation, **every cross-block entry of every section element is zero mod p**, not just entries of one chosen transvection.

## 3. The thick pivot cannot lift a transvection

For the conjugated section of H, consider its α-th block modulo p². In multiplying any two section elements, every correction to the α diagonal block through another component is a product of two cross-block entries, both now divisible by p. It therefore vanishes modulo p². This remains true if the intermediary block has height one: for a map into the thick α block the mandatory ascent and the zero mod-p condition together preserve the same divisibility under any lifts; the product is well defined modulo p². (If the intermediary height is smaller, a cross-entry that is zero in its own modulus already contributes zero.) Hence taking the α block modulo p² is an actual homomorphism from H to GL_(m_α)(Z/p²), lifting its natural representation.

But no element of order p in this lift can reduce to an elementary transvection I+E with E²=0,E≠0. Any lift is I+E+pB. Modulo p² its p-th power equals
```
(I+E)^p + p Σ_(k=0)^(p−1) (I+E)^k B (I+E)^(p−1−k)
= I+pE.
```
Indeed the summand is polynomial of degree at most two in k over F_p, and all three sums vanish for p≥5. The result is nontrivial. The field transvection has order p, so its image under the section homomorphism must have p-th power one, contradiction. This excludes every thick nonsingleton component, independently of its round-trip cost.

## Archive transfers
- [The shortest tall rotation's residual cohomology](shannon-shortest-tall-rotation-full-sixth-rung.md) distinguished a principal correction from a new outer motion; here cocycle vanishing removes an entire acyclic bank of potentially fake lifts, before testing the remaining integral pivot.
- [Petersen voltage transport](../05-knowledge/results/petersen_golden_seams_20261203/TRANSPORT.md) separates zero shadow from a nonzero return. Here the mod-p cross bank is normalized to zero, but the thick pivot retains the unavoidable p-th-power translation.
- [The two tilings / mixed commutator](shannon-aut-abelian-residue-dual-kernels-and-mixed-commutator.md) explains why separate local quotient reads are insufficient: the proposed section must be normalized simultaneously along every strict block layer.

No ordinary-Aut iteration is claimed here. It gives a complete criterion for a genuine integral splitting of the field quotient, and thus a way to distinguish which matrix chambers can be separated before computing the next ordinary group.