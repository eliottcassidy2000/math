# The regenerated center splits off at the first ordinary rung

For G=C_p wr C_p, p odd, the [unipotent tournament result](https://github.com/eliottcassidy2000/math/blob/93be91e4314e2cc1515b62dbdc84546f0f2fddbb/research/euler-odd-prime-unipotent-tournament-aut-center.md) gives Z(Aut G)=C_p. In fact this new center is a **direct factor** of Aut G, intrinsically singled out as the center though the chosen complement uses the original marking.

Identify the characteristic base with F_p[R]/(R^p−1), R the cyclic shift. Put I=(R−1), and let σ_ε substitute R↦R^ε for ε∈F_p^×. Every automorphism is given uniquely by
    b ↦ M b,    t ↦ v t^ε,
where v∈I, and M=f(R)σ_ε with f a unit of the base ring. Indeed conjugating R by M gives R^ε, and Mσ_ε⁻¹ lies in the centralizer of a single regular Jordan block, which is multiplication by a polynomial in R. Conversely the displayed relation, together with v∈I (the order-p condition on the image of t), defines an invertible map on G. Thus |Aut G|=p^(2p−2)(p−1)^2. At p=3 it is 324.

Write J=1+R+...+R^(p−1)=(R−1)^(p−1). Every unit f has a canonical scalar part f(1) and augmentation-unit part f/f(1). Put x=log R, using the truncated logarithm on I modulo I^p=0. The denominators up to p−1 are units. The usual logarithm identities hold by reduction of the rational formal power-series identities truncated below total degree p. In particular x is a coordinate on the augmentation algebra, σ_ε(x)=εx, and x^(p−1)=J.

Read the coefficient of x^(p−1) in log(f/f(1)). This is a homomorphism Aut G → additive F_p: the f-parts of composition multiply after one σ substitution, the logarithms add, and ε^(p−1)=1 makes the read invariant under that substitution. The v register does not enter. The central generator acts on the base by f=1+J; the read on it is one. Hence Aut G is the direct product of its central C_p and the kernel of this character. At p=3 the complement has order 108. No assumption of a splitting of the earlier central extension of G was used (that earlier diagonal is killed by the inner map).

As a consequence, the next ordinary automorphism group at least contains a copy of F_p^× acting by scaling the regenerated center while fixing this complement. That copy is not asserted to be central, and this note does not determine the whole next rung or show repeated center regeneration. The calculation isolates what survives in the marked augmentation register instead of just comparing group orders.
