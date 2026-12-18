# Prime-field Witt corner savings form a periodic square staircase

Use the [two-variable syzygy bound](https://github.com/eliottcassidy2000/math/blob/f30bbd36615caa7a0cd2527359d69f3877c47414/research/witt-two-coordinate-corner-sharp-syzygy-bound.md). Over F_p at cutoff N=p^a, a>=2, set E=lcm(1,...,2p-2). The saving from the monomial box has period dividing E as a function of a, and is always a square. More precisely let k0 be the smallest degree 0<=k<=p-2 of a nonzero pair A,B for which some homogeneous g of degree 2p-2, with nonzero middle coefficient, divides A x^N+B y^N. Set k0=p-1 if none exists. Then the exact saving is (p-1-k0)^2. This gives a finite coefficient-arithmetic test for every exponent without constructing the cutoff-sized box.

For a fixed g, the low-degree pairs, if any, generate a single rational line by the determinant argument. After its first nonzero pair in degree k0 the kernel dimensions are exactly max(0,k-k0+1), not merely bounded by them. Summing complementary degrees gives the square. Leading parts of smaller degree cannot improve the box. Also g has no projective root of multiplicity >=p, since any pth power of a linear factor would kill its middle coefficient. The field degree of every root is <=2p-2. For congruent exponents mod E, the two Frobenius substitutions thus agree at each root and their difference vanishes to order at least p there. This works in both standard affine charts, so it preserves every divisibility test and hence the optimal saving.

## Another exact coprime class over F5

At a≡-1 mod 840 the exact saving is **4**, not zero as at a≡1 mod 840 and not nine as after algebraic closure. Compare [Hadamard's different coprime class at a≡3 mod 8](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e3105d90fcf2987de86e0adf519cf147c0f6855d/sources/witt-odd-depth-prime-field-corner-galois-gap.md).

Over F5 use

    g = z^8+z^6+z^5+z^4+2z³+2z²+3z+4,
    (z³+4z+4) g = z^11+3z+1 = z(z²+3)^5+1.

The right-hand side is squarefree: its derivative is z^10+3, and if that vanished the polynomial would equal 1. Thus g is squarefree. At every root z of g, the field degree is <=8, hence z^(5^(a+1))=z. The displayed equation now reads (((z²+3)z^(5^a)+1)^5)=0, so g divides (z²+3)z^(5^a)+1. Homogenizing gives the degree-two pair. The z^4 coefficient is 1. A degree-one pair is forbidden by the coprime-depth Frobenius–Möbius obstruction, since gcd(a,840)=1. Consequently k0=2 and the saving is (5-1-2)^2=4.

## Complete F5 schedule and minimal period

[Neményi's certificate table](https://github.com/eliottcassidy2000/abstract-structures/blob/165e3d654b71998561356587b41751add5ce352b/abstract-concepts/witt-f5-corner-all-depth-exact-dimension.md) closes all other classes at p=5. The saving is 9 if gcd(a,840)>1, 0 if a≡1 mod 840, and 4 otherwise. In particular 840 is the *minimal* positive period, not only an upper bound: the zero set is exactly one residue class modulo 840.
