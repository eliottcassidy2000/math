# Exact center of any relay network, including zero-cost matrix chambers

Combine the [full block relay normal form](shannon-relay-network-zero-cost-component-full-order.md) with [Cauchy's acyclic center test](cauchy-acyclic-relay-exact-center-by-local-extensions.md). Fix odd p; register vertices have lengths h_i and endpoint ascent costs D_ij (capped at h_j). Let Q be the full elementary-shear subgroup. Collapse reciprocal zero-cost components α, with height h_α and size m_α. Denote by L⊂⊕_α C_(p^(h_α−1)) the reciprocal determinant lattice from the grounded spanning tree. All endpoint slots are actual shears, not merely potential coefficients.

The center Z(Q) is the direct product of a scalar kernel and an explicitly determined square-zero additive off-diagonal bank. The scalar kernel includes a tame part from full matrix chambers and a principal part computable by a single Smith matrix.

## 1. Central off-diagonal entries

For active endpoint i→j define
```
b_ij=max(D_ij, 0,
         max_(k→i active, k≠i) (h_j−D_ki),
         max_(j→l active, l≠j) (h_l−D_jl)),
b_ij=min(h_j,b_ij).
```
The max over an empty set is zero. The central off-diagonal bank is the direct sum, over all ordered i≠j, of C_(p^(h_j−b_ij)) in the corresponding matrix entries. In particular no nonzero central off-diagonal slot has either endpoint in a nonsingleton zero-cost component: a same-height internal elementary shear with unit coefficient forces its valuation all the way to the target height.

Proof: a matrix X commutes with the pure shear E_(j i)c precisely when X_(k j)c=0 for k≠j, cX_(i l)=0 for l≠i, and X_(j j)c=cX_(i i). This comes from comparing the single modified column with the single modified row. Hence each off-diagonal coefficient is tested independently by incoming transfers to its source and outgoing transfers from its target. The available coefficients range through the endpoint ideals, so testing a generator p^D suffices and gives exactly the displayed bound. Conversely those bounds make the off-diagonal collection N annihilate every pure shear on both sides. N is a sum of allowed elementary endpoint maps, so N²=0 and I+N is the product of those individual commuting shears, belongs to Q, and commutes with all of Q. This proof works in cyclic as well as acyclic networks; no topological order is needed.

## 2. The scalar kernel

The remaining diagonal entries must be common scalars inside each zero-cost component, since the internal unit elementary matrices force equality. For each active α→β write l_αβ=h_β−D_αβ. Then λ_β≡λ_α mod p^l_αβ, and the full block membership criterion from LDU is that the determinant vector (λ_α^m_α)_α belong to the reciprocal determinant subgroup.

Split units into Teichmüller and principal units. Every active underlying undirected connected component C has one common tame scalar, and its allowed values form the cyclic group of order
```
gcd(p−1, {m_α : α∈C}).
```
The determinant subgroup is principal, so the m_α-th power must be one on the tame part. In particular a singleton anywhere in C kills all tame scalar freedom. An isolated singleton also has no tame freedom, as expected.

For principal units take p-adic logs divided by p and put
T=⊕ C_(p^(h_α−1)).
Then the principal scalar subgroup is exactly the kernel of the homomorphism
```
Ψ : T → (⊕_(α→β active) C_(p^(l_αβ−1))) ⊕ T/L,
t ↦ ((t_β−t_α)_αβ, (m_α t_α)_α mod L).
```
The first family tests transport; the second tests actual group membership. All differences are well defined since l_αβ≤min(h_α,h_β). Thus the complete principal scalar Smith type follows from an ordinary finite-module kernel (use the weighted spanning tree basis for T/L). This also computes the exact order, with no enumeration of group words.

## 3. Independence and a check
For a central X∈Q, every diagonal block is scalar by the commutation equations; the off-diagonal bank above is necessarily square-zero. Each scalar tuple commuting with the pure shears has invertible entries (the full block pivots are invertible); remove X's off-diagonal part by a central I+N' using the reciprocal scalar coefficients. The resulting pure diagonal belongs to Q, so the determinant condition is necessary. Conversely any allowed scalar tuple belongs by the full block normal form, and multiplies freely with the central off-diagonal bank. Their intersection is identity, giving the claimed direct product.

For two mutually reachable singleton heights a>b, set d=a−b. The opposite arc entering the short source forces the short-to-long central slot to vanish, and the opposite arc leaving the short target forces the long-to-short slot to vanish. The scalar pair is (u,u^−1), u≡1 mod p^d, and commuting requires u=u^−1 mod p^b, equivalent to u≡1 mod p^b because p is odd. The center is therefore cyclic of length a−max(b,d)=min(b,d), agreeing with [Euler's independent two-leg calculation](euler-two-leg-relay-center-frattini-power.md).

## Archive transfers
- [Opposite tournament tilings](shannon-aut-abelian-residue-dual-kernels-and-mixed-commutator.md): the two strict halves share a determinant lattice, but centrality tests an incoming and an outgoing leg, preserving the named directional datum.
- [Petersen voltage transport](../05-knowledge/results/petersen_golden_seams_20261203/TRANSPORT.md): a closed return fixes a scalar only if all actual directions match; the grounded tree retains the loop receipt, while the congruence kernel tests attachment to neighbors.
- [f/g operation tetrahedron](../05-knowledge/results/f_g_tournament_platonic_three_to_five_20261208.md): the center requires both the mixed ordered product vanish and the two diagonal scalar reads agree. Neither determinant nor path height alone recovers the element.

This computes the center of an actual full finite shear group, not its next ordinary Aut or the ordinary tower's choice of relay network.