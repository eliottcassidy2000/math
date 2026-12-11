# A linear test for the lost binary reciprocity bit

This follows [Riemann's inverse Smith calculation](https://github.com/eliottcassidy2000/math/blob/d05f0a0d811be85fc16b9c9a9016e03d5955ce69/05-knowledge/results/riemann_cyclotomic_partial_wild_fourier_seams_all_subfields_20261211.md#inverting-the-smith-list-one-reciprocity-bit-can-still-be-missing) and complements the [odd tame-character splitting](https://github.com/eliottcassidy2000/math/commit/70bb2a990ded8b34f5ec1d2b51c93b22a29e29de). In residue characteristic two there is no even/odd projector, but the rank of the square-zero operator (N=1+I), where (I) sends (X) to (X^{-1}), is a small replacement invariant.

Let (E=ℚ_2(ζ_{2^a})), (K=E^H), (m=|H|ge2), (D=[K:ℚ_2]ge2), (A=ᵊa_K[X]/Φ_{2^a}(X)), (B) its normalization, (C=B/A), and π a uniformizer of K. Then
```
                                 inversion in H    inversion not in H
rank(N on B/πB)                   D(m/2−1)          Dm/2
rank(N on C/πC)                   (D−1)(m/2−1)      (D−1)m/2−1
```
Thus an unlabelled linear action on the normalized first reduction detects the reciprocity bit by a gap of D. Even the reduced seam cokernel alone detects it for D>2, by the gap D−2. At D=2 the two square-zero operators on the seam have the same dimension and rank and hence are isomorphic as plain binary involutions; this includes the Φ₈ example. This last obstruction concerns only the first seam layer with its linear action, not higher layers or a marked algebra.

## Calculation

In each branch use the tautological local parameter t=X−1. It is a uniformizer, so the reduction of that branch modulo π is the binary algebra R=F_2[t]/(t^m). The image of A in B/πB=R^D is precisely the diagonal ΔR: reduction of coefficients is the same in every branch and powers of t generate R. Consequently C/πC is the vector-space quotient R^D/ΔR. The action of I combines the branch permutation by the class of −1 with the same substitution τ:t↦t/(1+t) on every branch.

Put u=t²/(1+t). This is fixed by τ, and the elements u^j and tu^j, 0≤j<m/2, form a basis by their distinct leading degrees 2j and 2j+1. Since (1+τ)t=u, the image of 1+τ has basis u,...,u^(m/2−1); its fixed space has dimension m/2+1.

If −1 belongs to H, the branch permutation is trivial. The rank on B/πB is D times the local rank and intersection with ΔR has dimension exactly the local rank. Otherwise the permutation pairs the branches freely. On each pair the image is the graph of τ: (x,y)↦(z,τz), z=x+τy. It has dimension m and meets the global diagonal in precisely Δ(R^τ). Subtract those intersection dimensions to obtain the stated quotient ranks.

An exact binary elimination replay checked both rows in all 60 formal cases m=2,4,...,64 and D=2,4,...,32 with either branch action. It generated the matrix columns by the binomial expansion of t^i(1+t)^−i, and computed the quotient rank as rank([N | Δ])−m.
