# Multiple unitriangular shores separate ring digits from realizable group digits

Extend the [two-shore visibility calculation](https://github.com/eliottcassidy2000/math/blob/a13095f24a380a6200cfa3f69ab49a03f2171086/research/automorphism-loop-two-unitriangular-shores-invisible-action-grades.md) to any number k of shores. Let (A=\prod_i UT_{n_i}(\mathbb F_p)) act on (H=\bigotimes_i \mathbb F_p^{n_i}) by the tensor product of its natural column actions, and put (T=H\rtimes A). Set (L=\sum_i(n_i-1)) and (d=L+2-j) at upper-center level (1≤j≤L+1). Define
```
P_i(z)=1+Σ_(r=1)^(n_i−1)(n_i−r)z^r.
```
Then the exact new complement dimension at that level is `Σ_i (n_i−d)_+`; the allowed action-ring grade dimension is `[z^d]∏_i P_i(z)`. Their difference counts exactly the allowed digits involving at least two shores that cannot be realized in that complement grade. The ordinary complement upper-center read is zero, as in the two-shore example.

## Proof

Give a basis tensor (e_{a_1}\otimes\cdots\otimes e_{a_k}) level `Σ(n_i−a_i)` from zero to L. A tensor of matrix units of individual distances r_i, allowing the identity in unused shores, raises level by `Σr_i`. The lower augmentation flag I^sH is exactly the span of levels ≥s, by choosing s predecessor steps for each target; its dual upper annihilator flag H_s spans levels ≥L+1−s, by choosing a forward move of length s from any smaller level. For a fixed forward move the source coordinates that survive are mapped injectively to target coordinates, so cancellation cannot hide a forbidden level.

Thus the two-sided flag allows exactly displacements ≥L+2−j. The independent operator basis is all tensors of identities and strictly upper matrix units; the count at displacement d is the stated coefficient. It is independent because the action-ring map from the tensor product of subalgebras of End of each factor into End(H) is injective; equivalently a selected off-diagonal source–target transition names the changed factors and their entries, and identities on the untouched factors keep those coordinates unchanged.

For a single group element (a_i)_i, its smallest nonzero displacement is the least nonzero superdiagonal among all a_i−1: at that first homogeneous degree only pure moves can occur, and their supports are independent. Therefore the allowed complement has a_i−1 supported at distances ≥d in every shore. These elements automatically lie in Z_(j−1)(A), since d≥n_i−(j−1) for every i, with the ordinary series saturated once its class is reached. At grade d their action has only pure terms; any mixed term now has degree at least 2d. The pure entries are freely realizable by selecting the a_i, proving the group and ring dimensions and their difference.

For three equal shores `n_i=ℓ` and the grade with `d=ℓ`, there are no pure entries. The ring grade contains the three-shore term
```
Σ_{r,s,t≥1, r+s+t=ℓ} (ℓ−r)(ℓ−s)(ℓ−t),
```
which is of order ℓ⁵, and two-shore contributions are lower order. The leading constant of the three-shore term is ∫_{x,y≥0,x+y≤1}(1−x)(1−y)(x+y) dx dy=7/60. This supplies a stronger separation than the cubic two-shore case. It is a semidirect-product testbed, not a realization of an automorphism loop.
