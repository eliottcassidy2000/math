# Unequal XOR shifts: three exact planes and a fixed four-column quota

Use the four original paths and scaled address of the [aligned source height](absolute-shtuka-source-xor-aligned-height-exact.md), with the address direction distinct from all three view directions in the coefficient plane (e.g. that note's matrix). The source height need not come from a shared scalar model. Nevertheless all of its independent first derivatives at equal shifts exist, are exactly 1/2 per column, and the height is explicitly known on **three** unequal-shift hyperplanes.

Let β_i be the shifts for i=1,2,3 and γ for the half-scale address. Set a=log 2. Define
```
J0(β,γ) = 2γ + ∑_{i=1}^3 E[(N(0,a/2)+β_i−γ)_+].
```
Then
```
0 ≤ J0−J ≤ (2/√(πa)) min_{i<j}(γ−(β_i+β_j)/2)^2.
```
In particular exactness holds throughout any one of the planes 2γ=β_i+β_j, while the third view shift remains free. At equal shifts J0 is differentiable with derivatives (1/2,1/2,1/2,1/2). The quadratic bound gives that exact derivative for J, hence the quota is not just one chosen subgradient.

## Rank bound before integration

At a threshold b denote the view masses by p_i, address mass by w, and their pair-with-address masses by m_i. Define for a named pair
```
e_ij = w + p_i p_j − m_i − m_j.
```
In the Gaussian pair-with-address charts, one may compute this sum using two independent view normals X_i,X_j and the scaled address average (X_i+X_j)/2, with the three respective shifts. It is the probability of two events: both views active but address inactive, or both views inactive but address active. No common sample of the three views has been introduced.

The quotient views P_i=(U_i+W)/W have masses p_i−m_i. Their pair intersection has dimension at most e_ij: the exact expression is p_i p_j−m_i−m_j+d((U_i+U_j)∩W), and the last term is at most w. Thus the full-support circuit loses at most min e_ij in the projected plane (its kernel is the triple intersection of the P_i). The other part of the rank, inside W² after appending its named address line, is between 2w−min e_ij and 2w. For the lower bound project along the address line: all three inside views A_i=U_i∩W have nonzero coefficient in that transverse direction. For any pair, the deficiency of A_i+A_j inside W is w−m_i−m_j+d(U_i∩U_j∩W), at most e_ij. The full address line already contributes w. Therefore the total rank differs below its proxy ∑(p_i−m_i)+2w by at most 2 min e_ij, and never exceeds the proxy.

## Gaussian boundary loss and the source quota

For each pair write B_i=X_i+β_i, B_j=X_j+β_j, B_W=(X_i+X_j)/2+γ. The threshold integral of e_ij is the expected distance from B_W to the interval between B_i and B_j:
```
∫ e_ij db = E[(|γ−(β_i+β_j)/2| − |B_i−B_j|/2)_+].
```
The Gaussian (B_i−B_j)/2 has variance a/2 and density bounded by 1/√(πa), independently of its mean. Integrate over the tent of width twice the absolute misalignment to obtain the claimed quadratic bound. The proxy itself integrates to J0: ∫(p_i−m_i)db is E[(B_i−B_W)_+] from the respective view–address pair law, while the remaining centered address term contributes 2γ.

This gives local shift data for the actual pinned-source height interface without reverting to a scalar compatibility hypothesis. It does not solve the rank profile away from the exact planes or give the arithmetic prime-side defect.
