# The orientation squareclass descends through both reduced Smith sheets

The [Smith parent decoder](https://github.com/eliottcassidy2000/math/blob/539d9ce1ad0336f00a577d3299d5d4379f45df24/research/ramanujan_berggren_smith_pair_integral_decoder_local_sheet_law.md) recovers the parent over Q and exhibits a true second sheet at primes splitting √2. Does that second sheet change the local orientation answer, as the [volume-only two-sheet loss](https://github.com/eliottcassidy2000/math/blob/21edbbbe47bf6de2339b875e0c462c187b9a8971/research/berggren-fermat-spine-volume-two-to-one-orientation-loss.md) can? **No.** Keeping both Smith scalars loses the parent sheet but preserves the orientation quartic value.

Use x=n, y=m−n and the homogeneous orientation quartic Q(m,n)=3m⁴−16m³n+30m²n²−32mn³+27n⁴. Put S=2xy, T=2mn(m²−n²), U=T/S−3S/2=2x²+y² on the S≠0 chart. Expansion gives
```
Q(m,n) = 3y⁴ − 4xy³ − 8x³y + 12x⁴
       = 3U² − 2SU − 3S².
```
Thus the radical involution (x,y)↦(y/√2,√2 x) preserves Q exactly, in addition to both S and T. At an odd prime on the unit chart S≠0 mod p, equality of the Smith pairs mod p^k implies equality of Q values mod p^k, including on the locus where one square-root radicand becomes nonunit. For a twist −D, any nonzero DQ residue's certified valuation and leading unit are therefore identical on every compatible parent report. An all-zero report can still require deeper digits. This is a statement about reduced values of the two *named integer scalars*, not abstract Smith valuations.

**A conic behind the orientation.** Completing the square gives
```
3Q = (3U−S)² − 10S²,
4S²Q = 12T² − 44S²T + 27S⁴.
```
Consequently, on the Smith image the −3 orientation gate is exactly the conic b²−z²=10, with b=(3U−S)/S and z=Y/S when Y²=3Q. The two branch directions in the Smith slope are 3U/S−1=±√10. This is the quadratic subfield seen by the quotient, whereas the [full marked quartic root field](https://github.com/eliottcassidy2000/math/blob/4579a7f97cdd9c83a48fef912de78f41611bbbd4/research/berggren-parent-orientation-elliptic-curve-and-crt-count.md) is Q(√−2,√−5). Parametrizing the conic does not solve the parent problem: the conic slope also has to occur as a genuine positive primitive Smith image.

For the marked mod-7 pair (2,1),(8,5), the two parents differ while (S,T)≡(2,5). They both give Q≡3 mod7, as predicted. The [Platonic sheet model](https://github.com/eliottcassidy2000/abstract-structures/blob/48975df0bd6c8fbb12a8528ee43e0c6eaac0d28b/abstract-concepts/tetrahedral-ports-petersen-and-sheet-bit.md) separates sheet-sensitive observables; here the useful surprise is an arithmetic observable that is genuinely sheet-insensitive. The [prime-factor volume clock](https://github.com/eliottcassidy2000/math/blob/2652b3e99f40300a4a754eddd3b64e485cccf839/research/berggren-fermat-factor-volume-dyadic-clock-and-next-digit.md) explains why the product of the Smith entries alone can hide that orientation-critical mark. This does not identify the parent's two distinct child tests, give rational solubility of a prescribed twist, or establish a global descent.
