# A globally single-valued isothermal coordinate can leave three independent pressure periods

Use the [fixed-net Neményi normal form](../05-knowledge/results/five_stress_connection_atlas_20261112/STRESS.md), the [archived period warning](../05-knowledge/results/session318_reservoir_descent_20261113/INVERSE_MECHANICS.md), and the [companion and graph-span pentagon](../05-knowledge/results/nemenyi_mac_lane_conductor_pentagon_20261209/README.md). This note gives a sharp explicit real-mechanics example, not a statement about recovering a displacement or satisfying specified boundary tractions.

For a prescribed regular holomorphic coordinate Z, set h=(Z')². The known local form is q=h(A|z|²+Bz+conj(B)conj(z)+C) and locally dp=−2 Re(h(Az+conj(B))dz). Here A,C are real and B=b+ic. The other free coefficient p₀ adds a constant to pressure. On a planar domain with r holes the possible period map has rank at most min(3,r), since it reads only A,b,c. We realize rank three even with **Z itself globally single-valued and injective**.

Remove three closed disks of fixed radius δ<1/4 about 0,1,2 from an outer disk containing them. Choose positive ε sufficiently small and set
```
Z(z)=z+ε(1/z+1/(z−1)+i/(z−2)).
```
For any two points of the domain the absolute difference of the rational correction, before multiplication by ε, is bounded by 3|z−w|/δ² (subtract the fractions directly). Thus ε<δ²/3 gives injectivity and nonvanishing derivative. The squared derivative h is rational and single-valued. Let R_i=Res_(z=i) h, S_i=Res_(z=i) zh for i=0,1,2. Normalize each counterclockwise pressure period by 4π; its row in (A,b,c) is
```
(Im S_i, Im R_i, −Re R_i).
```
Direct Laurent expansion gives
```
(R_0,R_1,R_2)/ε²=(4+i/2, −4+4i, −9i/2),
Σ_i S_i=−2ε(2+i).
```
For example, writing H=Σ_j c_j/(z−a_j) with a=(0,1,2), c=(1,1,i), the simple residue of h=1+2εH'+ε²(H')² is −4ε² c_i Σ_(j≠i)c_j/(a_i−a_j)^3. The sum of residues of zh is its z⁻¹ coefficient at infinity; the squared term starts at z⁻³ there. Summing the three period rows gives (−2ε,0,0). The first two rows have determinant 18ε⁴ in their last two columns. The full period matrix therefore has determinant −36ε⁵, so all three local amplitude directions are independently obstructed.

Consequently the space of globally single-valued stress tensors in this fixed local family is exactly **two-dimensional**: A=B=0, with constant C and constant pressure p₀. Locally it is still the usual five-parameter family, and taking C sufficiently large keeps the deviator amplitude nonzero throughout the bounded domain. This realizes both full local dimension and the maximal three independent global losses on one explicit isothermal net. It does not assert all such global stresses have globally single-valued elastic displacement.

## The exact composition distinction

The pressure transport on any oriented path γ is translation by −2 Re∫_γ h(Az+conj(B))dz. It adds under concatenation, and graph spans keeping the endpoint states reassociate without changing the records: every four-segment Mac Lane pentagon commutes. A loop, however, can translate by any of the three independent periods. In this example making *all* loop returns identity is equivalent to A=B=0. The pentagon cannot impose that condition, just as commuting reassociation in the [conductor refinement](nemenyi-mac-lane-conductor-refinement-gauge-depth.md) does not make the five-step return identity. One is a literal real period calculation; the other is a finite arithmetic shear and a gauge-reconstruction problem.
