# The intermediate core for vector-valued subclock packets

Extend the [scalar all-rank formula](https://github.com/eliottcassidy2000/math/blob/9298edb17b9fbda9f90091a4b30640e6f958a35f/research/project11-quadratic-odd-subclock-shared-directions-all-ranks.md). Let K=F_q, H=F_(q²), J=F_(q^b) (b odd), E=HJ. Now B is a K-subspace of E^t, not necessarily E. Choose θ∈H\K, let U=JB, and put W=U∩θU. The exact common independently recoverable quotient is
```
(HB∩JB)/B ≅ (B∩W)/core_H(B),      b ↦ θb mod B.
```
Thus the common count is dim_K(B∩W)−2dim_H core_H(B); it cannot in general be obtained by replacing the first term with dim_K B.

**Proof.** The quadratic relation for θ over K also holds over J, so W is θ-stable: for x=θy∈U with y∈U, θx is a J-linear combination of x,y and is in θU as well. Consequently W is the largest E-subspace contained in U. The same argument with B in place of U gives core_H(B)=B∩θB. Any label of HB has form b₀+θb with b₀,b∈B. It lies in U iff θb∈U, equivalently b∈W because b already lies in U. Its class is zero iff θb∈B, precisely the H-core of B. This proves both directions and marks the kernel. Changing θ only multiplies the quotient map by a K-unit. Raw pooled reads still omit one common phase by CRT and instead give E B in the normalized label span (or the full ambient coefficient label space in the normalized spanning model).

Example: in E², let B=span_K{(1,0),(c,0),(0,1)} with c outside H∪J. Then U=E×J, W=E×0 and B has no nonzero H-core. There are two shared directions, even though the seed rank is three. This has no scalar counterpart in the nonexceptional rank-three case and shows why neither total field rank alone nor the odd-rank rule extends. It is the same labeled-subspace distinction as [recovering named linear bits from two Gilbreath banks](https://github.com/eliottcassidy2000/math/blob/671781f46d46c3ae5e8fc9f6e4ef03c78bd2674d/research/project11-quadratic-odd-subclock-two-plane-exact-census.md). It concerns a supplied local packet, not the released integral lift.
