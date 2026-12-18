# Sharp maximum prime-power return time of a marked line

For an integral determinant-one transfer M and a primitive marked line, consider the smallest positive n preserving the line modulo ℓ^h. The [exact Lucas lifting ladder](./tournament-clock-prime-power-return-exact-lucas-lifting.md) gives its value from the trace and the lower-left entry in a basis adapted to the mark. Optimizing it gives the following universal sharp maximum:

    ℓ^h for every prime power except ℓ^h=2;
    3 modulo 2.

The exception modulo 2 does not persist at higher powers. By contrast the projective line modulo ℓ^h has ℓ^(h−1)(ℓ+1) points, so its cardinality is not the sharp uniform upper bound above the first binary level.

Let c=v_ℓ(M_21), T=tr M, and U_0=0,U_1=1,U_(n+1)=TU_n−U_(n−1). If c≥h the return is 1. Otherwise let r be the first positive mod-ℓ zero of U and s=v_ℓ(U_r)≥1 (possibly infinite). The return is r·ℓ^max(0,h−c−s).

For odd ℓ, if T≡±2 mod ℓ then U_n is ±n up to its alternating sign, hence r=ℓ. Otherwise the matrix has distinct eigenvalues α,α⁻¹ over F_ℓ or its quadratic extension and r is the order of α². In the split case r divides (ℓ−1)/2; in the nonsplit case α has norm 1 and r divides (ℓ+1)/2. These cases are strictly smaller than ℓ even before accounting for valuation plateaux. The Jordan case gives the upper bound ℓ^h; the companion transfer of trace 2 has unit lower-left entry and U_n=n, attaining the bound for all h.

For ℓ=2, even T gives r=2 and the same bound 2^h, also attained by trace 2. Odd T gives r=3 but U_3=T²−1 is divisible by 8, so the return cannot exceed 3·2^max(0,h−3). This yields the exception at h=1 (e.g. trace 1 and unit lower-left entry), but for every h≥2 it is strictly smaller than 2^h.

## Exact maximizing trace classes at higher depth

For h≥2, equality requires c=0 and the trace class with r=ℓ and s=1. For ℓ≥5 this is simply T≡±2 mod ℓ: expand U_ℓ(2+x) to first order, giving constant ℓ and linear coefficient binomial(ℓ+1,3) divisible by ℓ, so x divisible by ℓ leaves valuation exactly 1. The first-order formula follows by induction in the recurrence or expansion of the continuant. Negating T changes only an overall sign. At ℓ=3 use U_3=T²−1 directly, so T is a unit but is not ±1 mod 9. At ℓ=2 use U_2=T, so T≡2 mod 4.

Thus the binary 3-cycle really is a one-digit alias: its first lift is unusually flat and is never extremal at higher precision. The maximizer preserves a *named* line and concerns modular return times, not the real spectrum or the existence of a global arithmetic object.
