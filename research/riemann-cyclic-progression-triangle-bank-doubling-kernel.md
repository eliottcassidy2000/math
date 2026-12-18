# The progression-only triangle bank splits into doubling clocks

In the [31-label cyclic Steiner packing](https://github.com/eliottcassidy2000/math/blob/e0b5a90903adb37d44d5ff713cdcd232e38d26d5/research/tournament-triangle-sharp-n-vs-3q-bound-and-31-bank.md), a three-term arithmetic progression cannot be part of a cyclic Steiner system: its repeated edge difference makes one edge occur twice under translation. These unavoidable leftover triples form a natural triangle reader in their own right.

For any prime p≥5, retain only progression triangles on Z/p. Write c=[F_p*:⟨−1,2⟩]. On switching classes this bank has **nullity (p−1)(c−1)**. On its image the minimum nonzero report weight is always **three**, even when it cannot distinguish the input classes. At p=31 there are 465 progression reports, rank 375, and 60 lost switching bits. Thus repeating 3- and 5-cycle language alone misses the specific obstruction: the nonzero signed differences on this board split into three actual doubling clocks of length five. On p=5,7,11,13 the reader is injective; p=17 is the first failure.

## Wire the signed difference clocks

Write f_d(x) for the edge flip on {x,x+d}, with f_{−d}(x)=f_d(x−d). Let T be the translation operator Tx(x₀)=x(x₀+1). The observed bit t_d(x) on the progression starting at x with step d gives
```
f_(2d) = t_d + (1+T^d) f_d .
```
Choose one signed difference orbit and start at d. If its length is h, then 2^h≡ε (mod p) with ε=±1. Close the recurrence at the signed boundary f_(2^h d)=f_d for ε=1 and T^(−d)f_d for ε=−1. The product of the multiplier factors is Σ_(a=0)^(2^h−1)T^(ad), by binary expansion. Since 2^h=mp+ε with m odd, that product is N+1 if ε=1 and N+T^(−d) if ε=−1, where N=Σ_(a=0)^(p−1)T^a. Thus with zero reports the initial f_d on each orbit can be any even-weight row, all later rows being determined. This gives (p−1)c edge-mask null directions. Cut switches form a (p−1)-dimensional subspace inside the kernel, giving the claimed switching nullity.

## The kept code still detects any two report changes

For each orbit a proposed report word is realizable iff its inhomogeneous return belongs to the image of N, i.e. is constant. A single marked report at step j contributes the translate of a progression of length 2^(h−1−j), evaluated modulo parity on the p positions (its step is 2^(j+1)d). Its class modulo constants is a nonempty nonconstant progression of length 2^(h−1−j) mod p, up to complement. For different j the sizes modulo complement are distinct because h is the first signed return. Within one j, two different translates do not agree modulo constants: the progression is nonconstant on a prime cyclic board and an odd number of bits cannot split into two sets of equal size. Hence no nonzero word supported on one or two reports satisfies the return in all its orbits. A single flipped physical edge appears in exactly three progressions (two as consecutive sites and one as endpoints), attaining weight three.

This is a literal [dyadic clock](https://github.com/eliottcassidy2000/math/blob/f283a40b4c9acbd3ac1cb59c507b71f690bc4b40/research/collatz-shared-square-joins-sharp-31-32-pell-witness.md) on signed edge offsets. The echo 31/32 here comes from the period 2^5≡1 mod 31, not a Collatz descent result. This gives a kernel and a distance for a particular surviving read bank, not an assertion that all nonprogression orbits can be packed into cyclic Steiner systems.
