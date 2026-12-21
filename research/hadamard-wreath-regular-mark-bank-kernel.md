# Exact kernel of all regular subgroup marks

Use the [regular subgroup census](hadamard-odd-prime-regular-tournament-marks-normalizers.md) and the [ordinary automorphism description](erdos-tournament-wreath-two-conjugacy-marks-recover-inner-group.md). Let W=R⋊<s>, R=F_p[t]/(t^p−1), with s acting by multiplication by t. Set D=F_p(t−1)^(p−1) and I=(t−1)R. Regular subgroups H_v are indexed by v∈R/D. An ordinary automorphism has parameters (u,b,r) with u∈R^×, b∈I, 1≤r≤p−1; the base map is v↦uσ_r(v) with σ_r(t)=t^r, and s↦b s^r.

Choose 1≤j≤p−1 with jr≡1 mod p. The image of the positive lift of H_v may be taken as (uσ_r(v)+b,s^r)^j. Thus the exact action on the regular marks is affine:
```
v mod D ↦ (1+t^r+⋯+t^((j−1)r))(uσ_r(v)+b) mod D.
```
The multiplier in front has augmentation j, so is invertible. If all marks are fixed, v=0 forces b∈D. Next v=1 forces the product of the two unit factors to equal 1 mod D, and v=t−1 forces r=1 by comparison modulo (t−1)² (p is odd). Conversely r=1, b∈D and u∈1+D fix all marks. So the kernel is C_p². The first coordinate consists of inner shifts, but the second is the outer central shear. Its action adds only a diagonal element to a base vector and so cannot change any regular subgroup, even when individually named. The full affine action is faithful modulo exactly that kernel, not just modulo an unspecified lost factor.

On the p W-conjugacy classes of marks, the carry c(v)=v(1) changes by u(1)/r. Thus the split class is fixed by all automorphisms, and any one named nonzero class has index p−1 stabilizer. Pair that nonzero class with the conjugacy class of one positive fiber rotation: the latter forces u=t^k and hence u(1)=1, and the nonzero carry then forces r=1. All choices of b are inner in this situation. This recovers Inn(W) with one marked element class and one twisted subgroup class, replacing the quotient rotation class in Erdős's repair with the actual cyclic elliptic-type mark. The split regular mark cannot replace it.
