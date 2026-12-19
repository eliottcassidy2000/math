# The stable periodic-mask image for ax+b Collatz maps

[Abel's two-extra-pullback test](https://github.com/eliottcassidy2000/abstract-structures/blob/9d49a4109d4df4588a964c7cfa0e60f6c8454419/abstract-concepts/tt-rigidity-collatz-pullback-two-extra-digits.md) eliminates all nonconstant periodic masks for ordinary Collatz. With an odd offset b other than 1, that conclusion changes in an exact way. This is about factorization through equal-time fibres, not about whether orbits terminate.

Let T(n)=n/2 for even n and an+b for odd n, where a,b are positive odd integers. Fix a mask period 2^s m with m odd. Say a periodic mask C is in the jth pullback image if C=F∘T^j for some F, not assumed periodic. Let m₀ be the largest divisor of m coprime to a, and d=gcd(m₀,b). For any set of labels, the image at depth s+2 already equals the stable image at **every greater depth**. Its masks are exactly
```
C(n)=G(T^s(n) mod d),  with G(2a y)=G(y) on Z/dZ.
```
Thus the stable label space is completely determined by the orbits of multiplication by 2a on the offset-supported modulus d. Ordinary Collatz has b=1, hence only constants. For a=3,b=7 and m=7, four independent classes survive (zero and the three ± pairs), because 2a=−1 mod 7.

## Necessity

At depth at least s+2, the mask is constant on equal-time fibres at each earlier depth. Since n and 2^s T^s(n) have the same time-s output, write C(n)=g(T^s(n)) with g(y)=C(2^s y), which is periodic mod m. At s+1, write C=F∘T^(s+1): its section F(y)=C(2^(s+1)y) is periodic mod m. Comparing n=2^(s+1)y and n+2^s m yields F(y)=F(2ay+b) modulo m, since the last step acts on opposite parities. Residues differing by m/gcd(a,m) have equal affine image; iterating this factorization strips all primes dividing a. Then g=F∘T is periodic modulo m₀ as well: modulo m₀ its even and odd branch outputs have equal F-values by the affine invariance.

For odd x, the equal-time collisions T(x)=T(2ax+2b) and T²(2x)=T²(4ax+4b) imply
```
g(y)=g(2ay+2b)=g(2ay+4b) modulo m₀,
```
after putting both inputs behind the same s halvings. Odd positive x exhaust all residues modulo m₀, and for the second collision dividing 2y by 2 covers the same residues. Since 2a is invertible modulo m₀, the two right terms force translation invariance by 2b, whose generated subgroup is precisely the multiples of d. The remaining equalities become G(y)=G(2ay) modulo d.

## Sufficiency at every depth

For any such G and any integer t≥0, put F_t(y)=G(2^t y mod d). On the even branch F_t(T(n))=F_(t−1)(n) for t≥1, and on the odd branch the same identity holds by b≡0 mod d and G(2a z)=G(z). Therefore F_t(T^t(y))=G(y mod d). This realizes C as a pullback at depth s+t for every t. Its required period holds because n and n+2^s m have the same first s branch choices, and their time-s outputs agree mod m as in the elementary prefix calculation for ordinary Collatz.

## Number of independent marks

Multiplication by 2a preserves the additive order e of a residue modulo d. The residues of additive order e are units modulo e in their natural coordinates; their cycles all have length ord_e(2a). The number of independent label classes is therefore ∑_(e|d) φ(e)/ord_e(2a), using order 1 at e=1. This gives an exact test of which information the periodic mask can retain before any proposed comparison to automorphism types.
