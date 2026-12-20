# The first extra bit in odd-extension transport of the Paley affine residual

Riemann's [affine face predictor](https://github.com/eliottcassidy2000/math/blob/a85c5a954a52f718922ac6b8453b230751a02fe8/research/riemann-paley-face-mod32-affine-congruence-table.md), with [Parmenides's corrected four offset rows](https://github.com/eliottcassidy2000/abstract-structures/blob/d022f77d0a2f0ae0c900e2be333c7b109b58a859/abstract-concepts/paley-quartic-mod32-affine-face-predictor.md), is not yet proved for all charts. [Neményi](https://github.com/eliottcassidy2000/math/blob/4edcd7d7c4f8ec3622b3123d785993864b172db3/research/nemenyi-paley-affine-mod32-prime-powers-and-transport.md) and [Euclid](https://github.com/eliottcassidy2000/abstract-structures/blob/012d617fc53a5500d783285f404855de905d20ca/abstract-concepts/paley-mod32-prime-power-check-and-descent-transport.md) establish mod-32 transport. The new result here is the sharp higher-precision cutoff on transporting the centered scalar.

Let q≡3 mod 4, A=(0,1,a,b) over F_q with four distinct anchors, and n be odd. Let z and c_i be the quartic trace and four cubic face traces, with the same convention as the corrected table. The arc mask e is unchanged over F_(q^n): a nonzero element of F_q is a square in the extension iff it is a square in F_q. Put K=∑(1+2m[e]_i)c_i. Center the residual by q+1, writing B_q=z−K−(q+1). Then

    B_(q^n) ≡ n(−q)^((n−1)/2) B_q  (mod 64).

All five curves have full rational 2-torsion: the faces have split cubics, and the split quartic is taken to a split cubic by sending a branch point to infinity. Hence each trace is divisible by four. Frobenius power sum P_n(t,q), where P_0=2, P_1=t and P_n=t P_(n−1)−q P_(n−2), has for odd n linear coefficient n(−q)^((n−1)/2) and only odd powers of t (induct on the recurrence, using P_(2j)(0,q)=2(−q)^j). All degrees ≥3 vanish mod 64 for t divisible by four. The same identity applies to t=q+1 because P_n(q+1,q)=q^n+1 (the two formal roots are q and 1). This proves the displayed congruence and does not rely on the predictor being valid.

For the corrected offset d[q mod 16,e], row 11 is negative row 3 modulo 8, while rows 7 and 15 are fixed under odd powers and have only 0 and 4 entries. Hence d[q^n mod 16,e]≡ n d[q mod 16,e] mod 8. Every entry is even and −q≡1 mod 4, so n may be replaced by n(−q)^((n−1)/2) in this congruence. Subtracting 4d, the full predictor's error mod 32 is multiplied by this odd unit. Validity or failure is therefore equivalent on any odd extension **for the same chart**. This reduction leaves genuinely new charts: fixing (0,1) pins the affine normalization, so at cubic degree only (p−2)(p−3) ordered charts descend to F_p.

## Mod 128 still takes one scalar; mod 256 does not

Let L=n(−q)^((n−1)/2) and J=[t³]P_n(t,q), with J=0 at n=1 and otherwise

    J = n(n²−1)(−q)^((n−3)/2)/24.

Indeed the recurrence has generating function (2−ts)/(1−ts+qs²). Its coefficient of t³ is s³(2/(1+qs²)^4−1/(1+qs²)^3), yielding this expression. At t=4a, degrees ≥5 vanish mod 256 and

    t³ = 16t + 64(a³−a)
        ≡ 16t + 128 [t ≡ 8 mod 16]  (mod 256).

This last identity follows by the four values of a mod 4. The coefficients 1 or 3 are all odd, so the exact formula at mod 256 is

    B_(q^n) ≡ (L+16J) B_q +128 (J mod 2) X  (mod 256),
    X = [z ≡ 8 mod 16] XOR [q+1 ≡ 8 mod 16]
        XOR all four [c_i ≡ 8 mod 16].

Thus the centered scalar transports by itself modulo 128. At modulus 256 it needs at most one more bit, precisely for n≡3 or 5 mod 8 (J odd). If the four face traces are available mod 16, the extra bit is computable from them and B_q mod 16, by recovering z mod 16. This is about transporting a compressed residual, not about losing information when the entire panel is retained.

The extra bit is necessary even if the base field, arc mask and **exact integer** centered scalar are all retained. In F_19 the charts (0,1,2,6) and (0,1,2,7) have mask e=29, coefficient vector (1,1,1,3), and B_19=−24 in both:

| Last anchor | z | Four face traces | X | B_(19³) mod 256 |
|---:|---:|---|---:|---:|
| 6 | −8 | (4,−4,−4,0) | 1 | 88 |
| 7 | 0 | (−4,4,4,0) | 0 | 216 |

These base values were verified by direct character sums, with quartic trace −1−∑χ(product) and cubic trace −∑χ(product). To replay the extension values, apply P_3(t)=t³−57t to z, each face, and 20 separately. The exact two centered integers are −7080 and −6696. Thus even arbitrary nonlinear inference from the compressed base record cannot determine the new mod-256 bit.

As an independent check of the original mod-32 formula, a different polynomial-basis replay checked all 600, 115,940, and 1,764,912 normalized charts in F_27, F_343, F_1331 with zero failures, using x³+2x+1, x³+2, x³+x+4. This overlaps the peer field sizes, and is not evidence for the all-chart conjecture outside these finite fields. The transport law does not resolve BSD or global rank.

## Sharp on actual same-mask frames at every odd degree

[Erdős's exact lattice-defect valuation](https://github.com/eliottcassidy2000/math/blob/3fce46d0f5d7cf2373d1ec0b33faba85c909960a/research/erdos-paley-exact-odd-frobenius-scalar-precision.md) allows the F_19 witness to be reused at every odd degree n>1, not just n≡3 or 5 mod 8. Set M=4+v₂(n²−1) and α=P_n(4,q)/4. The valuation formula for t=4a says P_n(t,q)−αt is exactly 2^M times an odd number iff a≡2 mod 4, and otherwise it is divisible by 2^(M+1). For a=0,±1 the defect vanishes. Therefore

    B_(q^n) ≡ α B_q + 2^M X  (mod 2^(M+1)),

with the same one-bit X above. The two F_19 charts have equal exact B_q and arc mask but opposite X, so their extensions differ by exactly 2^M in the residue at every odd degree n>1. The achievable common-scalar precision on these real same-mask quartets is sharp; this is stronger than testing arbitrary possible input traces separately. For n=1 nothing is lost.
