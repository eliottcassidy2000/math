# Exact third-rung index at the first wild thickness

At n=2p+1, p≥5, [the corrected carry](https://github.com/eliottcassidy2000/math/blob/d4335d7afabab60a5f6a096a01d96cc9592bd9ba/research/hadamard-thick-affine-first-genuine-third-rung-at-2p-plus-one.md) gives p normalizer cosets. There are **exactly p**. This identifies the whole third ordinary group via its additive normalizer, but does not prove that the third group is complete.

Normalize g∈N_Aut(A)(H) to fix 1 and y as in the [2p proof](https://github.com/eliottcassidy2000/math/blob/a47a08c1b62189a1505d823de860b74ab2f028af/research/hadamard-thick-affine-two-rungs-through-double-character-collision.md). It commutes with scaling and T:y↦y+p. Weight 2 now allows
```
g(y²)=c y²+a y^(p+1)+b y^(2p).
```
The last coefficient is modulo p. In gT(y²)=Tg(y²), the coefficient at y^p gives
```
a p(p+1)+b binom(2p,p) p^p = 0 mod p^(p+1).
```
Since binom(2p,p)≡2 mod p, this means a≡−2b p^(p−1) mod p^p, the entire precision of that cyclic line. At y the same comparison gives
```
2p(c−1)+(p+1)p^p a + 2p·p^(2p−1)b = 0 mod p^(2p).
```
Hence c−1≡b p^(2p−2) mod p^(2p−1). These identify g(y²) exactly as y²+b(y^p−p^(p−1)y)². Composing with g_(-b) fixes y² as well as 1,y, because the coefficient of y² modulo p in the corrected top vector is zero.

For degrees i=3,…,p−2 only one upward alias i+p−1 is available. Comparing T at one degree below that alias kills it, and comparing at i−1 fixes the diagonal, exactly as in the 2p proof. Its S₂ and S₃ argument then fixes all remaining degrees except possibly 2p. To check the even degree 2p, use y↦y+y³ on y^(p−3) for p≥11: its top target has binomial index (p+3)/2≤p−3 and unit coefficient. At p=7 use y↦y+y⁶ on y⁴, whose last term is y¹⁴. At p=5 use y↦y+y⁵ on y², whose last term is y¹⁰. In the exceptional cases y⁶ and y⁵ are already fixed by S₂. In every case any term of degree beyond 2p is zero, and the other surviving terms are fixed. This forces g(y^(2p))=y^(2p). Therefore the normalized maps are precisely the corrected shears.

Since A is characteristic in the second affine group, its ordinary Aut is the affine group with this full normalizer: cocycles are principal by the central scalar −1, as in the characteristic-translation argument. Therefore index p is an exact ordinary third jump, not merely the order of a visible quotient.
