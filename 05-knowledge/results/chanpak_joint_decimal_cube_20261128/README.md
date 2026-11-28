# The decimal lift and the extra five-adic clock

2026-11-28. Companion to the [64-phase centered cube](../chanpak_decimal_centered_cube_20261128). One can follow both marked endpoints of the original mod-1024 clock **and** keep the decimal endings 999 and 001. Four decimal digits, if allowed to move, bring in a genuine factor of five: the longest clock goes from 8 to 40 at ten binary bits, or from **64 to 320** at fifteen binary bits. Keeping literal 9999/0001 endings instead rules out the extra factor.

## 1. The original clock lifts uniquely with fixed decimal endings

The [earlier decimal rank-four controller](../chanpak_decimal_rank_four_20261116) identified the common modulus \(128000=\operatorname{lcm}(1024,1000)\); the [normalized tower work](../decimal_1024_extensions_20261116/EXACT.md) recorded \(128-125=3\) as a pure-cubic norm identity and an exponentiated Collatz arrow. Here that same carry controls the **two signed readings**, not a count decoder by itself.

For midpoint \(\delta\equiv32u\bmod1024\), require \(\delta\equiv0\bmod1000\). Then the unique lift of the midpoint is \(84000u\bmod128000\): it is divisible by 1000 and \(84000\equiv32\bmod1024\). Its next midpoint is \(-4000u\bmod128000\), because it squares to zero and \(3\cdot84000\equiv-4000\). Thus both endpoints lift to the signed-thousands move \(-4000u\pm1\); the marks retain the suffixes 999 and 001. Starting at \(u=1\), the coefficients of 1000 along this lifted cycle are \(84,124,116,92,20,60,52,28\), then return to 84.

For the whole common precision, cubing preserves the gap iff \(128000\mid6\delta^2\), or \(800\mid\delta\). The 160 compatible midpoints are \(\delta=800z\bmod128000\), and their squared term vanishes. Their action is \(z\mapsto3z\bmod160\). The factors mod 32 and 5 have cycle counts respectively \((2,3,2,2)\) and \((1,0,1,0)\) at lengths \((1,2,4,8)\). Two cycles of lengths \(a,b\) combine into \(\gcd(a,b)\) cycles of length \(\operatorname{lcm}(a,b)\), so the full census is **2 fixed, 3 of length 2, 18 of length 4, and 10 of length 8**. The fixed-thousands orbit above is in the zero mod-5 fiber; the other four decimal midpoint classes are \(200,400,600,800\pmod{1000}\) and form a 4-cycle.

## 2. Change the precision and separate the two transports

For binary precision \(b_0\in\{10,15\}\) and \(j\ge0\) decimal digits put \(M=\operatorname{lcm}(2^{b_0},10^j)=2^b5^j\), \(b=\max(b_0,j)\). The gap test gives exactly \(2^v5^w\mid\delta\), where \(v=\lfloor b/2\rfloor,\ w=\lceil j/2\rceil\). Work in the two local coordinates \(\delta/2^v\bmod2^s\) and \(\delta/5^w\bmod5^r\), with \(s=\lceil b/2\rceil,\ r=\lfloor j/2\rfloor\). Division here means the indicated projection on multiples in the corresponding prime-power ring.

On the five-adic coordinate the multiplier is \(3\). On the binary coordinate it is \(3\) for even \(b\), and \(3+2^{s-1}\) for odd \(b\): the common extra term at odd \(b\) is the image of \(\pm3\delta^2\), and after normalization this is \(2^{s-1}u^2=2^{s-1}u\bmod2^s\). In both cases \(\delta^3=0\) locally. Both multipliers are units, so these pair transports are reversible. The local binary order is \(2^{s-2}\) since the multiplier is 3 mod 8. The local odd order is \(4\cdot5^{r-1}\) for \(r\ge1\): order four mod 5 and \(3^4-1=80\) add precisely one bit of valuation base 5 per fifth power. At \(r=0\) there is no odd clock. The maximal total period is therefore
\[
2^{\lceil b/2\rceil-2}\,5^{\max(\lfloor j/2\rfloor-1,0)},
\]
attained with unit local midpoint coordinates in the nontrivial factors. In particular the third decimal digit doesn't introduce a period beyond the binary one, but the fourth makes the mod-25 clock visible. At fifteen binary bits and four decimal digits, the binary multiplier is the exceptional signed \(-125\bmod256\) while the five-adic multiplier is \(3\bmod25\). The independent cycle lengths 64 and 20 give 320.

There is a precise reason not to use the same signed-\(125\) multiplier on both factors: at compatible midpoints and \(j\ge1\), the factor \(128+3\sigma\delta+\delta^2\) in the signed-\(125\) error is a 5-adic unit. Agreement with the actual cube therefore requires \(5^j\mid\delta\), which kills the odd clock. Fixing decimal endings \(10^j-1,1\) is exactly \(\delta\equiv0\bmod10^j\); with \(j=4\) this also kills the odd clock but allows unit binary midpoint coordinates since \(v\ge4\) for the two binary precisions considered. Thus 40 and 320 are genuinely joint-precision periods, not periods of the fixed decimal endings.

The [literal wheel and Mills theorem](../chanpak_mills_buenos_aires_periodic_20261128) realize any fixed finite schedule of these compatible modular phases with actual \(+2\) pairs in the corresponding shells (the infinite statement uses \(c>3/2\), and the density-one local statement uses \(c=3/2\)). If layering Buenos Aires filters over nonzero decimal phases, the residue at 5 must remain compatible; at primes coprime to \(10\) use CRT as before. At \(c=3\), selecting the same endpoint mark at the next phase preserves the parent's cube residue. It does not preserve the underlying integer gap through physical cubing.

Run python3 replay.py for the finite census, both endpoint transports, maximal periods, and the fixed-decimal lift.
