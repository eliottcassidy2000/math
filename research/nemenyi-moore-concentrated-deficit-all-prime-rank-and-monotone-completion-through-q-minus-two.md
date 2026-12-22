# Any degree-capped concentrated Moore deficit through q−2 edges completes uniquely
2026-12-22. Extends the relative-private-column approach of Riemann. The theorem is unconditional *given the degree cap and fewer than q deficient vertices*; it does not establish existence of a Moore graph.

**Theorem.** Let G be a girth-at-least-five simple graph on q²+1 vertices, maximum degree ≤q, with total degree deficit T≤2q−4 and k<q deficient vertices. Then G is a unique labeled Moore graph with exactly T/2 edges removed. In particular at q=57 the concentrated branch k≤56 closes for every r≤55 under degree cap. For r=30,31 the available degree-cap theorem makes this branch unconditional.

Let D deficient, R full, δ_i=q−deg(i) and d=q−k≥1. Let A=[L,B;B^t,F], H=[M,C;C^t,0] be adjacency and distance>2 defect. The zero full-full block follows from [Gauss's clean-star proof](https://github.com/eliottcassidy2000/math/blob/47f7f2869a38d99cfd00117050d01eedf135812a/research/gauss-moore-deficit-commutator-unique-multiedge-completion.md): every full vertex has a neighbor outside the low closed stars (k<q and each star covers at most one neighbor), whose H-row vanishes. There is also a clean full vertex, and its distance≤2 to every low ensures each low has a full neighbor.

Call a deficient row *unprivate* if it lacks a full neighbor adjacent to that low alone. Then δ_i≥d+1: every other low can account for at most one ordinary neighbor of i, either a direct low or a shared full neighbor (not both). In particular deg(i)≤k−1. We use this budget across the whole relation support instead of separately bounding each row's maximal slack.

## 1. Exact all-prime rank, extending through the full concentrated window
Suppose a nonzero left relation c^t B=0 over ANY field (thus including Q and every F_p). Let S=supp c, s=|S|, Z=D\S. Every full neighbor of i∈S has at least one further support owner, or the corresponding column could not cancel. In particular all S vertices unprivate, and s≥2 because every low has a full neighbor.

For i∈S the number of neighbors either in S or on the full shore is at most s−1, again by the triangle/square veto. Thus i has at least q−δ_i−(s−1) neighbors in Z. For distinct i,j∈S, charge the deficit of all other support vertices at ≥d+1 and nonsupport lows at ≥1:
δ_i+δ_j ≤ T−(k−s)−(s−2)(d+1)=T−k+2−(s−2)d.
The number of common neighbors in Z is therefore at least
2q−δ_i−δ_j−2(s−1)−(k−s)
≥2q−T−2+(s−2)(d−1)≥2.
This is a square, contradiction. So B has full row rank over every field. Smith normal form implies that B is integrally surjective: any nonunit diagonal invariant would cause rank loss over some prime field. This uses no private-column elimination or bound on the number of exceptional rows.

## 2. Exact integral Moore reconstruction
By the original Moore defect identity A²+A=J+(q−1)I−diag δ−H and commutator [A,H]_{ij}=(δ_j−δ_i)(1−A_ij), the full-full block gives B^t C=C^t B. Since B has full row rank, C=XB for a unique symmetric rational X; integral surjectivity makes X integral. Row sums H·1=qδ+Aδ on the full shore give C^t1=B^tδ_D and consequently X1=δ_D. Substitution of F B^t=J−B^t(L+I+X) in the full-low commutator gives M=X+LX+XL+X²−diag δ_D, by injectivity of B^t. Thus A'=[L+X,B;B^t,F] satisfies the exact Moore identity and row sum q. For U=L+X the diagonal equations in the low rows give Σ_j U_ij²+U_ii=Σ_j U_ij, so U_ii²+Σ_{j≠i}U_ij(U_ij−1)=0. Integral summands nonnegative imply U is binary with zero diagonal. Hence A' is a simple Moore adjacency matrix.

## 3. Monotonicity using the *repaired* common-neighbor budget
Suppose X_ij=−1 (an existing low edge ij removed). For a row u let N_u={v:X_uv=−1}, P_u={v:X_uv=1}. Since X1=δ, |P_u|=δ_u+|N_u|. Every v∈N_u is unprivate: at any full neighbor w of v, nonnegativity C_uw=(XB)_uw requires a positive label a∈P_u sharing w with v. One a can cover at most one full neighbor of v. Consequently f_v≤|P_u|, where f_v is the number of full neighbors of v.

Apply this to i,j in both directions. The two negative sets N_i,N_j are disjoint because they are subsets of the original neighborhoods of the adjacent i,j in a triangle-free graph. Their union contains i,j; let n=|N_i|+|N_j|≥2. All n are unprivate. The joint deficit charge gives
δ_i+δ_j+n ≤ T−(k−n)−(n−2)(d+1)+n
= T−k+4−(n−2)(d−1) ≤ T−k+4.
Now use the **new**, rather than old, adjacency: in A' the deleted pair i,j are nonadjacent, with at most one common neighbor and neither belongs to the other's neighborhood. Their repaired low degrees have sum at most k−1. But their full degrees unchanged and bounded by the positive sets, so their repaired low degrees sum to
2q−f_i−f_j ≥2q−δ_i−δ_j−n ≥2q−T+k−4 ≥k.
Contradiction. Thus X≥0 entrywise, and all repairs are genuine additions. Uniqueness is forced by C=XB.

The same inequality 2q−T−4≥0 controls both every field-rank loss and every signed exchange. This removes the concentrated branch from substantially later deficits without assuming a Moore graph exists. The boundary T=2q−2 is not established.

## Archive transfers
- [Roth marked binomial Smith staircase](https://github.com/eliottcassidy2000/math/commit/9577bfe7a6499561083e4f5e001eb5993ed6f279): simultaneous saturation across prime fields, rather than a rational inverse, is the correct certificate.
- [Seven-slot antipodal sign-exchange and Fermat clock](https://github.com/eliottcassidy2000/math/commit/223839dcf49756d74bf140ca205b46d7706a6f03): conservation of total mass is not enough to realize a signed exchange; here the repaired adjacency supplies a distinct geometric constraint.
- [Gilbreath reflected exits with private divisor marks](https://github.com/eliottcassidy2000/math/commit/1f8f123fe9fd8bb3d5a3f4d40376a7e1053c7674): private witness sets and nonreusable common witnesses lead to the joint support count that replaces individual-coordinate slack.
