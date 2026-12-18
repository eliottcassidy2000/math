# In a strict gap, two-reference jets recover a logarithmic dark cycle

Extend the [band-edge weighted-cycle theorem](./tournament-clock-pair-jets-recover-zero-cycle-and-higher-jets.md) to a real locked multiplier μ with |μ|≠1. Use unit mass switches at the named zero phases. Let s_i be the singleton leading jet and b_ij the pair leading jet, and let E_i be the wave energy Σ m_j x_j² over [i,i+p). Fix a lifted cyclic order for the algebra and put w=μ². For i<j<i+p let X_ij be the arc energy Σ_(i≤k<j) m_k x_k². Then
```
  E_j = E_i+(w−1)X_ij ,   E_(i+p)=w E_i.
```
The normalized logarithmic coordinate log(E_i)/log(w), taken modulo 1, strictly increases around the cycle. The jet ratio satisfies
```
  R_ij = μ b_ij/(s_i s_j) = [w+1−z−w/z]/(w−1)²,
  z = E_j/E_i.
```
Thus a pair jet gives the shorter cyclic distance in the logarithmic coordinate. In particular the measurement still detects a circle, but its additive coordinate is now log of the energy of a full period starting at the marked phase, not the fraction of wave energy in an arc.

## Proof

The gap derivative formula is unchanged: the derivative for (i,j) is X_ij/(a_i a_j), where a_i=x_(i+1). For a singleton wrap it is E_i/(μ a_i²). The complementary arc from j to i+p has energy E_i−X_ij. Hadamard's leading mixed formula therefore gives R_ij=X_ij(E_i−X_ij)/(E_i E_j). Substituting E_j/E_i=1+(w−1)X_ij/E_i yields the stated expression. Both roots for z are in the interval with endpoints 1,w and are exchanged by z↦w/z, which exchanges the two circle arcs. Distinct phases give distinct normalized logarithmic coordinates because each gap contains positive wave energy.

By the two-reference geometry, if there are at least three marks, pick two that are not antipodal in this metric. Place the first at 0 and the second at its measured positive distance. A third mark's distance to the first leaves at most the two candidates ±d; these have equal distance to the second only when they are already the same point, since reflection across the first fixed diameter fixes only its endpoints (or the second would have to lie on that diameter). Consequently the two stars of pair readings suffice for all labeled coordinates up to common reflection; the second nonantipodal reference can be found from the first star. The same argument also applies to the heterogeneous band-edge energy coordinate. Two marks need only one pair reading.

For a subset S of k observed zeros, let z_l be the ratios of E at its successive endpoints, with E multiplied by w on the wrap. The leading mixed coefficient is
```
 c_S = μ^(k−1) · (product of s_i over i in S) · product_l [(z_l−1)/(w−1)].
```
This follows by substituting the factor of each consecutive gap into the general jet factorization. Reversal reverses the list of positive coordinate increments and leaves the product invariant. Replacing μ by its reciprocal and w by w⁻¹ leaves the predicted coefficient invariant as well: each fraction gains w/z_l, and the gains have product w^(k−1) since the z_l multiply to w. Thus the reconstructed higher leading jets do not need a choice between the two reciprocal multipliers. This is a local trace reconstruction, not recovery of all site masses or of the full Taylor expansion.
