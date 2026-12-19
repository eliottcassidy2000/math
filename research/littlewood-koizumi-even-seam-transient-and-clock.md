# Even domino heights separate a transient from a reversible parity clock

This extends the [odd-height Mersenne seam clock](https://github.com/eliottcassidy2000/math/blob/2f3ee85096ead9462e5948b2c345565912c77c9e/research/littlewood-koizumi-seam-gilbreath-mersenne-clock.md) using the [all-height Smith calculation](https://github.com/eliottcassidy2000/math/blob/31f14928f197b0ad31cb40971a77494c7aefd470/research/riemann-koizumi-negative-cycle-all-height-smith-law.md) and the [named height restriction](https://github.com/eliottcassidy2000/math/blob/6f6bbfa2df5c84e50b3bd1ef48290dec2787bf9f/research/koizumi-cycle-both-seams-full-integral-smith-law.md). Work only in binary characteristic, where both physical seam signs agree. This is about a periodic parity model, not the anchored prime sequence.

Write the base cycle length as 2m, the height as n, and put m=2^a m_0, n=2^b n_0 with m_0,n_0 odd. Let e=gcd(m_0,n_0), r=2^min(a,b), tau=min(2^a,2^b−1). The first-layer presentation on a single shore gives

    A = F₂[w] / gcd(w^m−1, U_n(w)),
    U_n = (w^n−1)/(w−1).

Here two-port rotation is multiplication by w. The layer elimination works at even n too: S^(1−n) in the last equation changes which base parity class is used for the columns, but is a unit identification of the two classes, and the remaining operator acts by powers of w=S². Since odd cyclic polynomials are squarefree, the gcd is exactly

    (w−1)^tau U_e(w)^r.

The ordinary forward parity difference is multiplication by 1+w. The moving Gilbreath sweep with periodic boundary inverts that operator wherever it is invertible. The displayed factorization is a canonical Chinese-remainder split by these *named* operators:

- On F₂[w]/((w−1)^tau), forward difference is one nilpotent Jordan chain of length tau. No nonzero state survives indefinitely under repeated forward differences there. There is no globally unique inverse on this part. When tau=0 it is absent.
- On F₂[w]/(U_e^r), forward difference and its inverse both have order exactly r L_e for e>1, where L_e is the odd-height clock of width e. For e=1 this part is absent and its order is defined as 1. In particular, the old root clock is multiplied by a precise power of two instead of changing its odd part.

Proof of the second assertion: reduction to U_e forces the exponent to be a multiple of L_e; that order is odd as it is the lcm of orders of nonzero elements of finite fields of characteristic two. Each root of U_e has multiplicity exactly one in (1+w)^L_e−1 (the derivative does not vanish there). Raising an exponent by 2^j multiplies that multiplicity by 2^j; multiplying the exponent by an odd integer leaves it unchanged. Hence r L_e is the exact first return.

If heights are ordered by divisibility, their named restriction maps are reduction of polynomial quotients. Distinct new irreducible factors split off by CRT. Increasing an exponent at an existing irreducible factor does **not** split as an F₂[w]-map: any lift of 1 along F₂[w]/(f^v)→F₂[w]/(f^u), 0<u<v, is a unit and is not killed by f^u. Thus the odd-height statement about fresh factors does not say dyadic thickening supplies independent, rotation-equivariant registers.

For base length 24 at height 18, tau=1 and the reversible clock is 6. At height 24, tau=4 and the reversible clock is 12. For the genuinely nested heights 6→24 on that base, the 6→12 clock extension is nonsplit: the same two nonidentity cubic phases each gain extra primary depth. These are exact polynomial statements in a finite periodic model.
