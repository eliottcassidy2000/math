# Odd-prime twisted returns: cyclic centers are forced at minimum size

**PROVED for the central return constraint.** This is the odd-prime version of the [twisted-triangle center price](https://github.com/eliottcassidy2000/math/blob/1f73235926a27d67547093201fa243f66effe0c8/research/littlewood-twisted-triangle-exact-linear-center-price.md), formulated for the center alone. For odd p, take a finite abelian p-group C, an automorphism J, an element z of order p fixed by J, and a state w with
    J^m w = w+z,     m=p^s u,     p∤u.
The minimum order is **p^(s+2)**. If s≥1, the only underlying group attaining the minimum is cyclic. If s=0, both groups of order p² attain it. For an elementary abelian center the minimum instead is p^(p^s+1). With r independent fixed bits z_i each required to have a predecessor w_i for the same return equation, the exact elementary-abelian minimum is p^(r(p^s+1)).

This does not assert that a particular odd-prime triangle permutation induces this central return, or that the construction runs via ordinary Aut.

## Lower bound and equality construction

Replace J by its p-primary part. In fact J^(pm) fixes w, and the coprime-to-p part of J^m then fixes w by separating the commuting primary powers in the stabilizer of w. Thus the replacement keeps the stated return and fixes z. Now w has orbit length p^(s+1): the m-th power acts on it by adding a nonzero order-p element, so taking out the p^s factor in m leaves exactly p turns. Zero is outside this orbit, proving |C|≥p^(s+2). In the cyclic group of that order choose w=1 and J multiplication by 1+p. Then z=(1+p)^m−1 has exact valuation s+1 by the elementary binomial lifting identity for odd p, so J fixes z. For s=0 the same order is also achievable on F_p² by a length-two unipotent block.

## Why no other minimum group works when s≥1

Put n=s+2, let p^e be the exponent of C and r the number of cyclic factors. On C/pC the p-element J has order dividing p^ceil(log_p r). In the kernel of reduction any J=1+N with N(C)⊂pC has order dividing p^(e−1): raising to p increases the image divisibility by at least one, by the binomial terms. If r≥3, then ceil(log_p r)≤r−2 for odd p, and n≥e+r−1. The order is therefore at most p^(n−2), below the necessary p^(n−1). For r=2 the same bound works unless n=e+1, i.e. C=C_(p^e)⊕C_p.

In that last case e≥2. Write the automorphism in block form, with u₀≡1 mod p and the scalar lower diagonal equal to 1:
    J = [ u₀   p^(e−1) f ]
        [ v          1   ] .
In J^p, a term entering and leaving the small summand contributes a factor p^(e−1); two such excursions vanish at the large modulus. The one-excursion contribution to the large diagonal has coefficient binom(p,2) modulo p and hence vanishes for odd p. The large off-diagonal contribution has coefficient p modulo p and vanishes as well. On the small summand the p-th power reduces to the identity (the lower triangular unipotent reduction has length two). Thus J^p is diagonal with large multiplier u₀^p≡1 mod p², and its order is at most p^(e−2). This forces |J|≤p^(e−1), again one digit short. The cyclic group is the sole remaining type.

In a fixed cyclic minimum group with w primitive and z=p^(s+1)t nonzero, the p-power order choices are explicit. Write J as multiplication by 1+pc. The return fixes precisely the first digit,
    c·u·w ≡ t mod p,
leaving exactly p^s choices of c modulo p^(s+1).

## Elementary centers and independent returns

In an elementary abelian center write J=1+N with N nilpotent. Since J^m−1=N^(p^s) times an invertible polynomial in N, the possible nonzero fixed shifts form im(N^(p^s))∩ker N. Every Jordan block of length at least p^s+1 contributes one dimension to that space; shorter blocks contribute zero. Thus r independent shifts require at least r(p^s+1) dimensions, and r blocks of this exact length attain it. This adapts the [image-depth obstruction for twisted legs](https://github.com/eliottcassidy2000/math/blob/c8acd93f372707c651417cc00fb71f27da3ca150/research/weil-mixed-orbit-shared-commutator-center-depth.md) while keeping the abstract return constraint separate from its group carrier.
