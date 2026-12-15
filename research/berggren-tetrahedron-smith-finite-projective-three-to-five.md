# The literal Berggren tetrahedron: a Boolean collapse and a 3-to-5 opening

This is an arithmetic complement to the [tetrahedral XOR gate](rule90-tetrahedral-xor-tournament-dyadic-flat-seams.md), the [K4 representation atlas](../07-reflections/tetrahedral-k4-representation-atlas-tournaments-xor-berggren-h1-codex-20260816.md), and the [literal Platonic/Petersen comparison](../05-knowledge/results/three_to_five_duality_berggren_platonic_petersen_faces_20261208.md). The four points here are the actual parent and its three actual Berggren children in the integral triple coordinates, not four arbitrarily placed ports.

Let P=(a,b,c)=(m²−n²,2mn,m²+n²), with m>n>0 coprime and opposite parity. Write A,B,C for the standard three child images in the usual odd-leg-first convention: A=(a−2b+2c,2a−b+2c,2a−2b+3c), B=(a+2b+2c,2a+b+2c,2a+2b+3c), C=(−a+2b+2c,−2a+b+2c,−2a+2b+3c). With d=c−b=(m−n)², an integral change of edge basis turns the half-edge matrix (A−P,B−P,C−P)/2 into the columns (A−P,B−A,B−C)/2, namely

    [ d      2b   a  ]
    [ a+d     b   2a ]
    [ a+d    2b   2a ].

Subtract row two from row three to get determinant ab(a−d). Consequently the tetrahedron's Euclidean volume is 4ab(a+b−c)/3; it never vanishes on a positive primitive triple. Its exact half-edge Smith factors are

    1, a+b−c = 2n(m−n), ab.

Indeed the entry gcd is 1 since gcd(a,b)=1. The gcd of the two-by-two minors is gcd(ab,bd,a(d−a)): after subtracting row two from row three the only extra nonzero minors are −b(2a+d) and b(a+d), which lie in the same ideal. At a prime dividing a, but not b, this gcd has valuation min(v(a),v(d))=v(m−n), since the odd numbers m−n and m+n are coprime. At a prime dividing b it has valuation min(v(b),v(d−a))=v(2n), since d−a=−2n(m−n) and gcd(m,m−n)=1. No other primes contribute. The determinant gives the third factor. At (3,4,5) the volume is 32 and the factors are (1,2,12). Direct minors were checked for all 6,596 allowed pairs up to m=180.

## What the primes actually see

Over F₂ the half-edge matrix always has rank one, since the last two Smith factors are even. The four raw vertices themselves are identical modulo 2. A first extra digit can already distinguish primitive parents: the second factor is twice an odd number iff n is odd. This is distinct from, but complementary to, the Rule 90 observer, where simply changing any coefficient 3 to 5 leaves every XOR read unchanged. Neither Boolean equality gives equality of integral lifts.

Over an odd F_p, use t=m/n in P¹(F_p). Homogeneity preserves rank under change of representative, and the primitive pair never reduces to (0,0). The determinant vanishes exactly at t=0,∞,−1,+1: ab(d−a) factors using a=(m−n)(m+n), b=2mn and d−a=−2n(m−n). Rank is one at +1 (the first and third columns vanish) and at ∞ (the second column vanishes and the other two coincide), two at 0 and −1, and three everywhere else. Likewise the determinant vanishes to order two at +1 and ∞, and order one at 0 and −1. Thus the rank-three address count is p−3. At 3 there is no spatial tetrahedron on *any* projective address; at 5 there are precisely two spatial addresses, 2 and 3. For the five known Fermat primes 3,5,17,257,65537 the sequence is 0,2,14,254,65534. This is a finite-field opening, not a test for Fermat primality.

## Literal geometry: keep two different axes

The existing 3-to-5 archive notes that regular Euclidean maps are {3,6}, {4,4}, {6,3}, whereas the five Platonic symbols are {3,3}, {3,4}, {4,3}, {3,5}, {5,3}. These are the equality and strict-inequality cases of (p−2)(q−2)=4 and <4, respectively, with both entries integers at least 3. The tetrahedron is self-dual; the other four solids are two dual pairs. The Berggren tetrahedra above need not be regular and supply no bijection to the five solids. On the separate diameter-two Moore axis, degree 2 gives the pentagon and degree 3 gives Petersen, the antipodal quotient of the dodecahedral graph (as the existing atlas demonstrates). That quotient is a literal Platonic connection. Its pentagonal faces and the four singular projective addresses solve different incidence problems.
