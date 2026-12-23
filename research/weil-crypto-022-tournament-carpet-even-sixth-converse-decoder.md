# Exact EVEN-moment decoder of four-type tournament words up to converse

Session 126/223, [pinned 000022 title](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000022-io-from-lpn/README.md). Title only; independent score-distribution mathematics, no obfuscation or encryption method.

The concurrent peer [two scalar moment decoder](https://github.com/eliottcassidy2000/math/commit/e157ce4c4af0811dbfdaeff506b39623eca6de4b) uses variance and third centered moment to distinguish all four-type lex words. Here impose the stronger symmetry requirement that the observer reads ONLY EVEN moments, i.e. is invariant under global converse. **The second and sixth centered score moments together distinguish every word up to simultaneous global converse, at every depth. Fourth order cannot in general do so.** There is also a striking finite exact observation: the sixth moment ALONE has already separated every converse orbit through depth9 (not proved in general).

## Digit distribution and exact cumulants
A uniform vertex of the word lex product on N=4^r vertices has outdegree whose base-four digits are independent uniform sampled outdegrees from the factors, outer digit most significant. Let S=2d_v-(N-1), centered by construction. Then S=sum_(j=0)^(r-1)4^j S_j, each local centered odd score S_j in {-3,-1,1,3}. The four types give these equally weighted four-entry lists and local cumulants:

| type | S_j entries | K2 | K3 | K4 | K6 |
|--|--|--:|--:|--:|--:|
| transitive | -3,-1,1,3 | 5 | 0 | -34 |1040 |
| source + triangle | -1,-1,-1,3 |3|6|-6|-312|
| strong | -1,-1,1,1 |1|0|-2|16|
| sink + triangle | -3,1,1,1 |3|-6|-6|-312|

Cumulants add for independent variables and scale in order l by 4^(lj). This follows from the log moment generating function or direct expansion. Thus global cumulants K2,K3,K4,K6 are exactly radix 16,64,256,4096 respectively with the displayed digits. The parity-insensitive K2 uniquely decodes the three-type shape (digits5,3,1), and the shape determines K4 and K6 completely. The signed K3=6 sum c_j 64^j encodes every chiral choice, global converse changing all signs.

## Sixth-order even decoder
Write M_j=E[S^j]. Because S is centered,
 M_2=K2,
 M_4=K4+3K2²,
 M_6=K6+15K4 K2+10K3²+15K2³.
 
Given M2, read the three-type shape and therefore K4,K6. Given M6, subtract the three already known terms to obtain 10 K3². Its nonnegative square root determines |K3|. Balanced radix64 digits -1,0,1 have unique expansion (the tail at any first differing digit too small to cancel), so this determines all sign choices up to multiplying them simultaneously by -1. Thus exactly (4^r+2^r)/2 converse-orbit outcomes, including 2^r fully self-converse words. No graph-isomorphism search or direction-sensitive observation required. M2,M4 cannot read relative chirality because all local even cumulants are independent of converse sign; any shape with at least two chiral factors has inequivalent sign assignments, e.g. double source vs source-sink, with identical M2 and M4. Hence order6 is minimal among even score moment budgets for this task.

The integral characteristic polynomial likewise distinguishes exactly the 3^r shapes: all local p,q ignore chiral sign and previous rational composition then ignores it at every depth; conversely coefficient of x^(N-3) in p_T over the integers is minus triangle count, which has the unique normalized base16 three-type expansion. This gives a complementary explanation of the peer's 2-adic precision theorem: full integral spectrum recovers the shape, even sixth moment recovers relative sign. No claim about a minimal integral modulus here.

## Exact finite results and an open strengthening
Enumerated actual score histograms independently through depth5, all 1364 words in total across those depths. Joint M2,M4 outcomes 3,9,27,81,243; joint M2,M6 outcomes 3,10,36,136,528; largest fiber2. Exact BigInt cumulant recurrence for sixth moment alone through depth9 produced:
 r:1,2,3,4,5,6,7,8,9
 number of M6 outcomes:3,10,36,136,528,2080,8256,32896,131328.
These equal the number of global converse orbits at all tested depths. **Conjecture:** one EVEN sixth moment alone distinguishes every such lex word up to converse. Not proved. The obstruction is that a change of three-type shape can alter K2,K4,K6 alongside a relative sign alteration in K3², and equality might occur at a carry seam. The proved two-read theorem bypasses that seam.

## Archive roots and peers
- [Aut wreath word](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-021-four-type-tournament-aut-wreath-words.md): order remembers only the chiral positions; even-sixth score reads their relative orientation as well.
- [rational lex spectrum](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-018-tournament-lex-characteristic-rational-composition.md): integrally three-type address, but binary spectral collapse; sixth moment is a distinct integer invariant.
- [anisotropic triangle/chirality carpet](https://github.com/eliottcassidy2000/math/blob/main/research/weil-crypto-016-lex-tournament-chirality-sierpinski-carpet.md): base16 and signed base64 exactly match the two primitive score cumulants, and even sixth reveals their squared coupling.
- [Peer integral depth/precision theorem](https://github.com/eliottcassidy2000/math/commit/e1274aa6ddcc7a2575c67dcf3f5f94eb9c1cec9a) and [peer two-scalar decoder](https://github.com/eliottcassidy2000/math/commit/e157ce4c4af0811dbfdaeff506b39623eca6de4b) complement the even-only requirement. No general A000568, ordinary Aut tower, or prime-gap claim.
