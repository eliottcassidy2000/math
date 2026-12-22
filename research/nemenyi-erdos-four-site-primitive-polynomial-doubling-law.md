# Primitive four-face square cores from the elementary elliptic doubling map

Complement to the [paired-product gcd](https://github.com/eliottcassidy2000/math/blob/9d17b36ca5775024041be8a28be954d42b7fb530/research/nemenyi-erdos-four-site-critical-attraction-matching-gcd.md). The leading four-site exponent 1 is attained on the logarithmic scale **even imposing gcd(a,b,c)=1 for every height bound X**, via explicit polynomial families and no appeal to the distribution of rational elliptic multiples. This gives a constructive version of the primitive-face question, compatible with [the area-six elliptic AP construction](https://github.com/eliottcassidy2000/math/blob/26813e0b37f186cf982a3d4e307ddb223799272c/research/hardy-erdos-four-site-primitive-elliptic-discriminant-attraction.md). We do not obtain the sharp second correction.

## A primitive harmonic matching chart

Take even integer t>=2. Set A_0=t, B_0=1 and iterate the two-polynomial map

    A'=(A²+B²)²,
    B'=4AB(A²-B²).

This is the x-coordinate doubling formula for y²=x³-x, but the following elementary identities suffice:

    A'+B'=(A²+2AB-B²)²,
    A'-B'=(A²-2AB-B²)².

For j>=1 the positive integers A_j, B_j preserve A_j>B_j, A_j odd and B_j even. The first inequality follows from the second square identity (the rational ratio A/B cannot equal 1+sqrt(2)). At odd p common divisibility of A',B' implies common divisibility of A,B: if A²+B²=0 and AB(A²-B²)=0 modulo p, either both vanish or 2A²=0. So gcd(A_j,B_j)=1 by induction, also at 2. Their four factors A_j, B_j, A_j+B_j, A_j-B_j are pairwise coprime since the only possible extra common prime 2 cannot divide the three odd factors.

All factors except B_j are literal squares. In addition

    B_j = t(t²-1) R_j(t)²

where R_1=2, and the recurrence proves the identity over Z[t] because A_j and A_j±B_j are already polynomial squares for j>=1. Write d=4^j. Then A_j is monic degree d, B_j has degree d-1 with positive leading coefficient, and the squared factor R_j² has degree d-4. These statements follow from the same recurrence.

Now let u=B_j, v=A_j and set

    (a,b,c)=(u(u+v), 2uv, v(u+v)).

They are increasing, and gcd(a,c)=u+v, coprime to 2uv because u+v is odd. Thus gcd(a,b,c)=1 exactly, not just bounded. The paired products are U=W=uv(u+v)(v-u), V=2U. The four pairwise coprime factors are the four marked triple-face gcds, up to a possible factor of 2 (which only helps). Every odd prime dividing one of the square cores occurs in a triple cluster at depth at least 2.

## All-height leading law

For a fixed j, c~t^(2d), while the product of the four squared cores has degree 3d+(d-4)=4d-4. Let C be the product of their square roots, of order t^(2d-2). At each prime dividing C, the local triple moment divided by M_p^4 is bounded below by p^(v_p(C)) times a positive uniform constant. This follows already from the depth-k shared ball, whose probability p^-k times three weights q^k is q^k; the fourth weight is at least one. It also holds at p=2, since the corresponding three offsets are all divisible by the appropriate local power after a translation. At primes not dividing C, J_p>=1+4(M_p-1), by expanding the product of four nonnegative (w-1) terms and retaining singleton terms. Hence all other normalized factors have a positive convergent product, and the constant loss on primes dividing C is exp(-O(omega(C)))=C^(-o(1)).

Therefore A4>=t^(2d-2-o(1))=X^(1-1/d-o(1)) by choosing t the largest sufficiently small even integer with c<=X (for fixed j, c(t)~t^(2d), so c~X). Since j can first be fixed arbitrarily large, then X tend to infinity, the lower log exponent tends to 1. Combined with the matched-product upper bound,

    max_(0<a<b<c<=X, gcd(a,b,c)=1) A4 = X^(1+o(1)).

This order of limits is important: we have not proved that j may grow fast enough with X to resolve the sqrt(log X)/log log X correction. For each fixed j the lost exponent 1/d represents the four exceptional branch-root degrees of the rational doubling map.

Twenty integer fixtures for t=2,4,6,10,22 and j=1..4 check the three explicit squares, the B core, and the actual offset gcd.

## Relation to the shared mathematical themes

The [exact Catalan 4/27 chart](https://github.com/eliottcassidy2000/math/blob/5bb534e6cb16c0c35401414a1089bf18765aee76/05-knowledge/results/littlewood_seam_64_tilings_catalan_cubic_paley_4_27_20261212.md) relates the fixed three-root cover to the marked four-label line; here the three finite roots and infinity give exactly the four branch-factor coordinates. The [close CRT isogeny-distance construction](https://github.com/eliottcassidy2000/math/commit/fea29c621eb9ad6b58446446f1d2ee569b694d93) cautions against treating prime allocation as a physical close-factor certificate. The [degree/book K4 dictionary](https://github.com/eliottcassidy2000/math/commit/203fbbe921ef5aae0e3ec9688469e90e455a1518) keeps four-page overlap; here opposite edge products are an exact hidden additive triple. The primitive harmonic chart composes these distinct structures without claiming a transfer of BSD, Catalan, or pointwise #367.
