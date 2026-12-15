# The sharp-width mod-five tent has minimum admissible span 202 over all scales

The [sharp-width signed-tent result](https://github.com/eliottcassidy2000/math/blob/1952fdde5f1cad75b163aba74979e0adab5e7801/research/gilbreath-mod-five-sharp-width-admissible-signed-tent.md) gave minimum 202 in the unit family. This remains the exact minimum over **all positive integral scales**. The only attaining shapes are its two unit-scale reflections. No assertion of actual prime realization follows.

At width thirteen, the cited chamber classification forces the first magnitudes to be s times the tent `0,1,2,3,4,5,5,4,3,2,1,0`, with s a positive integer. Choose the ten nonzero increment signs, integrate once and translate the resulting minimum to zero, obtaining a 13-vector z of nonnegative integers. All half-gaps in this shape are `m+s z_i`, with m the positive minimum. Set (T=Σ_i z_i); the span is (2(13m+sT)).

## Exact wheel transfer across scales

For an odd prime p≤13, if p∤s, multiply the start and m by s⁻¹ mod p; the wheel is exactly the corresponding unit wheel. If p|s, the 14 offsets reduce to an arithmetic progression of step 2m mod p. They cover the entire field unless m=0 mod p. In that case all offsets are zero and every nonzero start is allowed. Thus the combinatoric cost of a scale at the active wheels depends only on its set of divisors among 3,5,7,11,13, and the remaining unit tests depend on the normalized m. CRT is valid because m can be chosen freely in the combined residue classes before increasing it by a period. Every p>13 is automatically admissible, and parity is automatic.

Across the ten-bit sign words the exact inventories of words allowing some m and start are **16** when 3∤s; **752** when 3|s and 5∤s; and **1024** when 15|s. The unit sieve shows all words admit the 7,11,13 wheels independently, and all sixteen surviving the unit mod-3 wheel also admit the unit mod-5 wheel. These counts do not mean that arbitrary m works.

## Eliminate nonunit spans at or below 202

The [exact replay](https://github.com/eliottcassidy2000/math/blob/09eb6d446e350865340171574b44da3eb9f24553/research/gilbreath-mod-five-sharp-width-all-scales-span.js) gives T≥25 for every sign word. Thus (13m+sT≤101) requires s≤3. For s=3 the scale rule forces m≥3, so (13m+sT≥114), impossible.

At s=2 the joint span and mod-3 constraints leave exactly one candidate: sign word 87 (least-significant bit first on the ten nonzero positions, bit one meaning positive), with m=3 and T=31. Its half-gaps are `3,3,5,9,15,7,17,7,15,9,5,3,3`. The offsets cover every class mod 5, so it is inadmissible. At s=1 the same finite sieve yields exactly the two known reflections at span 202, and no shorter span. This strengthens the minimum to every admissible sharp-width chamber of the classified type.

The arithmetic realization is unchanged: Dickson plus the composite guards of the earlier work would give infinitely many consecutive-prime packets, but the all-scales minimum is an unconditional finite wheel theorem.
