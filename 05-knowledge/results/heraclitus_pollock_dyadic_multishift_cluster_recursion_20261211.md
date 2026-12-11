# The dyadic Pollock density has an exact multishift recursion

The [exact two-point law](https://github.com/eliottcassidy2000/math/commit/2dd89fbbfd876e3d77648450682f2b1bee38b45e) extends to any finite tuple of distinct integer shifts. Beyond two shifts, translating an entire cluster toward the diagonal produces a power singularity rather than the two-point logarithmic one.

Use that paper's centered local density F and its sixteen-entry primitive table g, with F(z)=g(z)+2·1_(4|z)F(z/4) and g supported off 4Z_2. Let C(H)=∫∏_(h∈H)F(z+h) dz and let J_s(H) be the same integral restricted to z≡s mod 4, without renormalizing Haar mass. For s=0,1,2,3, partition H into the children D_s={(s+h)/4 : s+h divisible by 4} and the primitive shifts P_s={h : s+h not divisible by 4}. Then
```
J_s(H) = (2^|D_s|/4) Σ_(t=0)^3 J_t(D_s) ∏_(h∈P_s) g(s+h+4t).
```
The empty-set values are 1/4. For a singleton {h}, the value is (15,10,5,0)/8 in residue class s+h mod 4. Finally C(H)=Σ_s J_s(H).

Indeed, on z=s+4y the deep factors become 2 F(y+(s+h)/4), and the primitive factors are constant on each y mod 4 class because g has period 16. For any surviving pair the valuation of its difference drops by two at each descent. Thus distinct shifts ensure termination in empty or singleton states, proving finiteness and an exact rational evaluation for every input. No boundedness assumption at the diagonal is required.

## Whole-cluster scaling

Write k=|H|≥2, λ=2^(k−2), and M_k=∫g^k. For r≥2 all shifts in 4^rH are 0 mod 16. The primitive branch reads exactly M_k and all factors in the deep branch rescale together:
```
C(4^r H) = M_k + λ C(4^(r−1) H).
```
Therefore at r≥1, C(4^rH)=C(4H)+(r−1)M_2 for k=2, and otherwise
```
C(4^rH) = λ^(r−1) [C(4H)+M_k/(λ−1)] − M_k/(λ−1).
```
For example, with H={0,1,2}, k=3, the first rescaled value is C(4H)=25125/512 and M_3=31875/512. Hence C(4^rH)=(57000·2^(r−1)−31875)/512 for r≥1.

## Independent finite replay

Retain only scales 0,…,R, denoting the resulting periodic function by F_R. Choose R so that the translates of the omitted ball 4^(R+1)Z_2 are pairwise disjoint and every other retained shifted factor is constant on each such ball (sufficient: every difference has 4-adic scale at most R−1). There can be only one omitted factor at any z. Consequently
```
C(H) = ∫∏_h F_R(z+h) dz
       + (15/4)·2^(−R−1) Σ_(i∈H) ∏_(j∈H, j≠i) F_R(j−i).
```
This gives a separate exact integration, averaging the first term modulo 4^(R+2). Replay at R=4 checked 300 tuples spanning two through five shifts (75 deterministic shift tuples of each size), plus the displayed three-point sequence. This is a local refinement, not a five-tetrahedron witness count.
