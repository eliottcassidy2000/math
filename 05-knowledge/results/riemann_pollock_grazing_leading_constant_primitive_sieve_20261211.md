# A leading constant and a cubic primitive sieve in a Pollock grazing tube

2026-12-11. Work on the sum-5m−1 leaf of the [sharp grazing bank](https://github.com/eliottcassidy2000/math/commit/ce075a1f049f72be6aea01e7994d6204bdaab7a6). This result concerns its positive-carry chart and the one fixed four-column CRT class used in that paper, not every target in the bank. On that chart the count is asymptotic to an explicit constant, not just comparable to a power, and the primitive condition has local density of codimension four rather than two.

Use the notation H=Y^(1/6), λ=(16+2√10)^(−1/3), κ=λ/√3, P*=2√30 λ/5, θ=κ/P*, D=6√30+48√3. Let ε→0 with εH→∞. In the bank m∈[Y,2Y], d∈[Y^(2/3)/4,Y^(2/3)/2], count distinct targets N=5T(m)+md with five distinct positive indices, primitive in the sense gcd of their pair differences is one. Impose the CRT class of the paper (modulus L=23380940352, on a_1,…,a_4 in the positive-v lift), carry −1, and diameter at most W_0+(κ+ε)m^(1/6). The count is

    ( C + o(1) ) ε^(5/2) Y^(2/3),
    C = [∏_(p prime, p∤5L) (1−ρ_p/p^4)] * (Q^4−P*^4)/[15 L^4 (P*/2)^2 √B],

where Q=P* min(2^(1/6),(1/(2λ))^(1/4)), F(z)=6z²(z+1)−5/36,
B=8λ/(Dκ²) * [λ F'(θ)/(3F(θ))]², and ρ_p counts roots of
750x³−450x²+25x+24 in F_p. Equivalently the geometric volume is
2(Q^4−P*^4)/(15(P*/2)^2√B), and C is that volume times the Euler product divided by 2L^4. Numerically B≈1.05807, the volume is 0.128033, and C≈2.14186·10^−43. The small constant is due to fixing one CRT class.

## The limiting tube

Put b=a+1/5, s=b_1+b_2, δ=a_2−a_1, γ=a_3−a_4, T=b_3+s/3 by the sorting convention of the bank. Thus (δ,γ) are the two positive closing gaps. Use the coordinates

    q=s/H,   x=δ/(εH),   y=γ/(εH),   z=(T−θs)/(√ε H).

The compactness and stability bounds of the grazing estimate give bounded scaled coordinates. At εH→∞ the lift error O(1/H) is o(ε). With a positive-v chart, h_0/H→q/P*, so m/Y→(q/P*)^6 and d/Y^(2/3)→λ(q/P*)^4. The lower d constraint is inactive since λ>1/4. Consequently q∈[P*,Q] in the limit.

Write c=u+t in the normalized shape, with u=δ/(2h_0), g=γ/h_0 and t=T/h_0. In the exact grazing deficit identity
D c³−1=√30 G+8(λ_shape−√3c)^2(λ_shape+2√3c),
the linear part of G at the extremizer is
3κ(3κ+2P*)(δ+γ)/h_0. Dividing by 3Dκ² and multiplying by √30 gives a coefficient of exactly 1/2 on (δ+γ)/h_0, because √30(3κ+2P*)/κ=D/2. The transverse derivative of λ_shape as a function of T/s is −λF'(θ)/(3F(θ)): on the two closed walls the negative raw cubic is s³F(T/s). The two positive gaps change this normalized pair sum by O(ε); since T/s−θ=√ε z/q, all their contributions to that squared term other than the displayed derivative are o(ε). Also c−κ=O(ε). Thus the limiting cap is

    x,y≥0,    (P*/(2q))(x+y)+B z²/q² ≤1.

These expansions are uniform on bounded scaled coordinates with q bounded away from zero. Conversely the interior of this cap maps into the desired bank for large Y, using the exact CRT construction in the grazing paper. For fixed q the volume in (x,y,z) is
8q³/[15(P*/2)^2√B], from the area of the positive triangle at each z and ∫_(−1)^1 (1−w²)^2 dw=16/15. Integrating q gives 2(Q^4−P*^4)/[15(P*/2)^2√B]. Boundaries of the cap and radial interval have measure zero. The scaled mesh tends to zero in every direction (the smallest size before scaling is εH). The four-coordinate transformation has absolute determinant 2, so the density of the fixed CRT lattice in these unscaled coordinates is 1/(2L^4). The exact target decoder of the cited paper gives injectivity on this chart.

## Primitive density, not just coprime gaps

Let E=(-3,-3,2,2,2) and r=a+Ev, where Σa=-1, v=−Σa_i³−1. For a prime p dividing L the CRT gaps cannot both vanish, as in the fixed table of the grazing paper. At p=5 full equality of the r_i is impossible since their sum is −1. At any other prime all r_i are equal if and only if r_i=t=−1/5 and a=t1−Ev for a v obeying the carry equation. Expanding Σ(t−E_i v)^3 using ΣE_i=0, ΣE_i²=30 and ΣE_i³=−30 gives

    v = 1/25 +18v²−30v³−1,
    750v³−450v²+25v+24 = 0.

Each such v specifies one affine four-coordinate residue, and different roots give different residues (the entries of E are not all identical modulo p). Thus the bad density is exactly ρ_p/p⁴. At any fixed finite set of primes, CRT and the scaled Riemann sum give the product of their survival factors.

For the large-prime tail all bad primes must divide both positive gaps δ,γ. Write M=εH. For p∤L each of those gaps in an O(M) interval has O_L(M/p+1) candidates. Other coordinates have O(H·√ε H) possibilities. No p above O(M) divides a positive gap. Summing over p>Z, or simply over integers, bounds the bad count by
O_L(H²√ε(M²/Z+M log M+M)), so after normalization the limsup is O_L(1/Z). Let Z→∞. This establishes the asymptotic for primitive witnesses, not just the more restrictive coprime-gap witnesses.

## What the count retains

The radial coordinate has density proportional to q³ on [P*,Q] in the limiting count. After removing q from the transverse scales the signed shape offset has density proportional to (1−w²)² on [−1,1]. The two short marked gaps enter at identical linear weight, although the raw shape uses an S₂×S₃ chart with two different clusters. Neither that distinction nor the cubic primitive sieve is visible in the unmarked transitive tournament class. This is a weighted dictionary entry, not a tournament-metagraph distance law.

Finite residue check: testing all candidate common residues t and v directly in the carry equation gives root counts 5→0, 13→3, 17→1, 31→1, 37→0, in agreement with the cubic (with 5 treated separately).
