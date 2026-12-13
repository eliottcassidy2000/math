# One extra exact XOR rank at zero prime-pair cost on a dyadic subsequence

The [rank-cap frontier for literal prime-sum repair pairs](https://github.com/eliottcassidy2000/math/commit/f441eb380fd0256fa7130502c1ac2388ce8d22ca) can be attained with **one more exact rank** than its optimal capped construction, along infinitely many dyadic widths. The extra odd differences are prime-free, not merely cheap in the distinct-record count. This does not assert attainment at all dyadic widths or handle two or more extra ranks.

## A padding lemma for any fixed kernel

Let U be any fixed kernel supported on the low B−1 bits. At q=2^H with H>B, adjoin the vector D=q−2^B (ones in bits B through H−1). Its support is disjoint from U, there is a zero in bit B−1, and the addition raises rank exactly one. Write any new odd difference as D+a with a odd in U. Its entire set of distinct pair-label sums is

    q + L,    L = a + 2 − 2^B + 2b,
              b running over the submasks of (2^B−1) XOR a.

Indeed the upper bits are all toggled, so the free bits are precisely the low bits outside a. Define the odd anchor s_L=2^B+L=a+2+2b≥3. For the finitely many L, choose one prime divisor p_L of s_L, and set T to the LCM of the multiplicative orders of 2 modulo p_L (empty LCM one). If H>B and H≡B mod T, then q+L is divisible by p_L and strictly larger than s_L≥p_L. This exhausts all new odd differences. New even differences never give odd prime sums. Therefore at these widths the literal count of prime-sum repair pairs for U+⟨D⟩ is **exactly that of U on the same width**. The distinct prime cache and the per-XOR record count also do not change.

There is no new prefix direction: every new difference includes a high bit and omits bit B−1. The [carry-word coverage formula](https://github.com/eliottcassidy2000/math/commit/91737ce28cf1f0f4bfff366ce0093fe37fdc6888), which is independent of prime multiplicity, then shows that the asymptotic actual-successor coverage is unchanged.

For instance U=⟨1⟩, B=2 gives new sums q−1 and q+3. Taking H≡2 mod 6 makes them respectively multiples of 3 and 7. On 256 rows the new odd difference is 253, and its only sums are 255 and 259, both composite. For U=⟨1,2⟩, B=3, the anchors are 3,5,7,11,13,15; the clock T=60 gives H=63,123,… . Choosing 3 as the factor for 15 gives the same period.

## Exact-rank consequence

At target coverage α>0 let k be the smallest integer with α≤1−2^(−k). The capped lower bound 2^(k−1) in units q/log q also applies to exact rank k+1. Take U to be the low-k-bit kernel, and put B=k+1. Its k prefix directions already attain limiting coverage 1−2^(−k)≥α, and by [the multiplicity correction](https://github.com/eliottcassidy2000/math/commit/6075677e1bebcb36852cd5faf30ef8563364c55e) its 2^(k−1) odd differences cost one unit each. Padding as above realizes the lower bound at exact rank k+1 along the clocked widths. More generally, any specified nonempty finite prefix set keeps its precise limiting coverage and coefficient with a single extra rank. The argument preserves the whole prime-pair count at each clocked width, not merely its first-order coefficient. It leaves the 64-row repair minimum 224.
