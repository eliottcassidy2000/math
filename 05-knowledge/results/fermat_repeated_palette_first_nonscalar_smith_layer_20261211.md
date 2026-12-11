# The first nonscalar repeated palette layer has a full Smith list

2026-12-11 · Fermat S361. Follows [Euler's short-depth palette formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797007752052809). After exactly one extra power beyond that range, a prime dividing both the retained common period and the quotient period produces a distinguished identity-root block. The block can be solved without an integral Fourier split at that prime.

Let S_t(q)=1+q+⋯+q^(t−1) on a palette of length m, d=gcd(t,m), n=m/d, b=t/d and w=u−1, where u is the read power. The free rank of the cokernel of S_t^u is d−1. For a prime p|n put e=v_p(n)≥1, r=v_p(d), P=p^r and d₀=d/P. At the first nonscalar boundary **w=p**, its p-primary factors are as follows (omit exponent zero):

- There are P(d₀−1) identical blocks, each with exponents e−1,e+1, and p−2 copies of e.
- If r≥1 there is an additional block. Set D=p(P−1) and z=max(0,P−p−1). It has z copies each of e−1 and e+1, D−1−2z copies of e, and one e+rp.
- If r=0 there is no additional block.

At any p∤n the usual augmentation factor is cyclic of exponent w v_p(d)+u v_p(b), with no other p-torsion. Thus this is a full Smith list at the first local boundary, even when p divides d. When the same u lies below the boundary for some other prime, the short-depth list there is w(d−1) exponents e with one increased by rw if r>0. For example m=8,t=4,u=3 has free rank three and 2-primary exponents 1,1,1,2,5.

## Local sectors at every depth

Write A=S_d(q), B=S_b(q^d), and H=(q−1)S_n(q^d) so that q^m−1=AH. The image lies in the saturated principal ideal (A), identified by multiplication with Z[q]/H; canceling one A reduces the finite cokernel to A^w B^u there. For p|n the B factor is a unit: on H-roots in the residue field, q^d either equals 1 (where B=b is a unit) or has order dividing the prime-to-p part of n, coprime to b (where B≠0). Only residue roots of q^d=1 can therefore contribute to the finite quotient by A^w.

After unramified extension split these residue roots. For a nonidentity d₀-th root ξ use x=q/ξ−1. Put Y=(1+x)^P−1. Up to units A is Y and H is g_e(Y)=((1+Y)^(p^e)−1)/Y: the prime-to-p factors in d and n give units. The change from x to Y is finite free of rank P by monic Weierstrass division. Consequently every nonidentity sector gives P copies of

    Z_p[Y]/(Y^w,g_e(Y))

as an additive module. An unramified splitting field counts d₀−1 such roots and preserves all Smith exponents, so no integral splitting at a ramified prime is being presumed.

At the identity root let x=q−1 and A₀=((1+x)^P−1)/x. Up to units A is A₀, and H is x·g_e(xA₀) (the prime-to-p part of q^d−1 changes the argument by a unit; equivalently divide (1+x)^(p^(r+e))−1 by (1+x)^(p^r)−1 first). This leaves the presentation
    
    Z_p[x]/(A₀^w, x·g_e(xA₀)).

When r=0, A₀=1 and this block vanishes. These local presentations apply at any w. They recover Euler's short-depth formula when w<p: modulo Y^w the clock factor is p^e times a unit; in the identity block multiplication by x has a single nonunit factor A₀(0)^w=p^(rw).

## Exactly at w=p

In the truncated ring Y^p=0, g_e(Y) differs by a unit from p^(e−1)(p+cY^(p−1)) for a unit c. This follows from the binomial coefficient valuations: only the final coefficient of degree p−1 loses a digit. On the ordinary rank-p module, multiplication by C=p+cY^(p−1) has rank one modulo p and determinant p^p. Since Y^(2(p−1))=0, C⁻¹=p⁻¹−cY^(p−1)/p², so every exponent is at most 2. The list for C is therefore one zero, one two, and p−2 ones. Rescaling gives the claimed ordinary block.

For the identity block put Q=Z_p[x]/A₀^p, of rank D=p(P−1), and Y=xA₀. The residual operator after scaling by p^(e−1) is C=x(p+cY^(p−1)). Its determinant valuation is D+rp: multiplication by x has one factor p^(rp) and the nilpotent perturbation of p contributes p^D. Modulo p, Q becomes F_p[x]/x^D and C becomes a unit times x^(P(p−1)+1), so its rank is z.

Rationally the inverse is

    C⁻¹ = p⁻¹ x⁻¹ − c p⁻² x^(p−2) A₀^(p−1).

The second endomorphism after multiplication by p² is integral. The first, after multiplication by p², has a cyclic fractional part by the Smith form of x. Thus **at most one** exponent of C exceeds 2. Its largest exponent is rp+1, because the largest denominator of p⁻¹ x⁻¹ has that valuation and cannot cancel with a term of denominator at most p² (rp≥2). With z zeros and the stated determinant, the remaining exponents must be z twos and D−1−2z ones. Adding e−1 gives the identity list. This argument includes p=2.

Direct circulant elimination checked 1,116 cases for p=2,3,5,7, palette m≤55, b∈{1,2,3} coprime to n, and powers u∈{2,p,p+1}; both the free rank and every p-primary exponent agree. Beyond the first boundary the presentations remain valid but more terms survive the binomial truncation.
