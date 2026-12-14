# The Rule 90 Frobenius lift needs half-shifts already modulo eight

This continues the [prime-bit, Cayley-tournament and two-leg bridge](https://github.com/eliottcassidy2000/math/blob/ecda6019941a35c28db9cb255e216241de7f662c/research/rule90_prime_parity_cayley_chan_pak_two_leg_shtuka_20261214.md) and its [inversion-quotient atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/965fc11786fa1e07ab0e8d2597ad18f1533e5106/abstract-concepts/rule90-two-leg-inversion-quotient-and-marked-tournaments.md). It isolates a different carry from the order-dependent comparison in the absolute-difference rule. Even the linear spatial symbol has an arithmetic cost if asked to keep the exact Frobenius time-doubling identity.

Let u=T+T^(-1) and let σ send T to T² and fix the scalars. In characteristic two, σ(u)=u². Ask for a lift U of u such that σ(U)=U² exactly at the specified precision.

## The first two arithmetic digits

Over any Laurent ring containing the integer powers, work first mod 4 and write U=u+2v. The square of U is u²=u(T²)+2 mod 4, so v(T²)=1 mod 2. On the infinite integer lattice, substitution is injective and the unique answer is U=u+2 mod 4.

At mod 8 write U=u+2+4w. The equality requires

    w(T²) = u+1   mod 2.

The right side contains the odd shifts ±1, so there is **no Laurent-polynomial mod-8 lift on integer spatial addresses**. If half-shifts exist, the unique answer is

    U = u+2+4(1+T^(1/2)+T^(-1/2)) mod 8.

On an odd ring T^n=1, each coefficient has a unique preimage under doubling. The same formula holds with 1/2 replaced by the inverse of 2 mod n. Thus the exact mod-8 lift is unique on each odd cyclic ring, but requires taps at the maximal cyclic distance (n−1)/2. No bounded-radius stencil represents these lifts across arbitrarily large odd rings. This is already an obstruction over an 8-element coefficient ring; a higher-precision ordinary integral stencil cannot fix it.

## Every subsequent digit really needs the next dyadic address

Pass to the group algebra with spatial exponents in Z[1/2] and complete coefficients 2-adically. In characteristic two the substitution σ is now bijective. Suppose U_k solves the equation mod 2^k. Write U_(k+1)=U_k+2^k c_k where c_k is a mod-2 Laurent polynomial, represented by its coefficients 0 or 1. Modulo 2^(k+1) the square is unchanged, so the unique recursion is

    σ(c_k) = (U_k²−σ(U_k))/2^k mod 2.

In particular c₁=1 and c₂=1+T^(1/2)+T^(-1/2). For k≥2 the largest dyadic denominator needed by c_k is *exactly* 2^(k−1). To see the induction, take k≥3 and write U_k=U_(k−1)+2^(k−1)c_(k−1). The residual at level k is the sum of

    (U_(k−1)²−σ(U_(k−1))−2^(k−1)σ(c_(k−1)))/2^k,
    U_(k−1)c_(k−1),
    2^(k−2)c_(k−1)².

The first term uses only denominators ≤2^(k−3) (the numerator is divisible by 2^k by the previous correction). The third vanishes mod 2. The second, mod 2, is u c_(k−1). The nonzero highest-denominator part survives multiplication by u: integer shifts preserve its exponent coset relative to the smaller lattice, and the Laurent group algebra is a domain. Applying σ^(-1) therefore introduces the next denominator, with no cancellation from the first term. This forbids an all-precision exact lift on any *fixed* finite dyadic cover of the spatial lattice.

On odd cyclic rings the recursion works at every precision and commutes with the ring projections for divisibility of odd widths. On the spatial perfection it is the same multiplicative lift usually described by Teichmüller representatives; see [Bhatt, Example 6.1.6](https://www.math.ias.edu/~bhatt/teaching/mat679w17/lectures.pdf#page=44). The recursion above proves the particular locality statement without needing the general construction.

## The continuous comparison

Without changing addresses there is an integral identity, just not the Frobenius one: u(T²)=u(T)²−2. On the real circle T=e^(iθ) this is x→x²−2 on x=2cos θ, semiconjugate to angle doubling. So one can have an integral address-local Chebyshev relation, or an exact Frobenius squaring relation after successively refining the address lattice. Their difference is precisely invisible in characteristic two. This does not build an absolute shtuka, and neither repair recovers the comparison and integer-height data discarded from the prime half-gap array.

## Finite replay

For odd n=3,5,7,9,11,13,17,23,31,63, compute ordinary cyclic polynomial products and substitution. Starting with u mod 2, add the coefficient error at position 2i to coefficient i at each precision. Exact replay through modulus 2048 agrees at mod 8 with a constant coefficient 6, the original shifts ±1, and coefficient 4 at the inverse-doubling pair; overlapping taps add modulo 8, as at n=3. At n=7 the five nonzero taps are (index, coefficient)=(0,6),(1,1),(3,4),(4,4),(6,1).
