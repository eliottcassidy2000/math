# The two minimum-modulus cap-seven guards have no hit through 10²⁰

[Gauss found the minimum guard modulus](https://github.com/eliottcassidy2000/math/blob/2b0304315096325766ec2a9d51d7e08b52e53fd5/research/gauss-gilbreath-cap-seven-minimum-guard-modulus.md) for the nine-run shape `765154515673`. [Littlewood enumerated its two classes](https://github.com/eliottcassidy2000/math/blob/009599c3288c0b98bfa8a8be2143aca790498171/research/littlewood-gilbreath-cap-seven-guard-count-and-size-frontier.md), and [Lagrange excluded them and their reflections through 10¹⁹](https://github.com/eliottcassidy2000/math/blob/fce14ae8cb8daae43e04edfe8657dd671fa96e98/research/lagrange-cap-seven-minimum-modulus-guards-height-1e19.md). Here the same four progressions are excluded through 10²⁰.

| Orientation | Starts | After shared five-prime wheel | After all marked tests through 1,999 | Survive compositeness witnesses |
|---|---:|---:|---:|---:|
| Forward | 105,833,926 | 5,007,763 | 1,273 | 0 |
| Reverse | 105,833,926 | 5,007,792 | 1,294 | 0 |

This covers only the two minimum-modulus classes and their reversals, **not** the distinct 96 cutoff-37 classes, all phases of the shape, or all nine-transition cap-seven shapes. It neither rules out the known prime hit at a different phase nor proves an all-height maximum.

The forward classes are 1,003,093,216,403 and 1,288,301,476,223 modulo L=1,889,753,189,610; reflect with r↦−110−r. The code verifies that the guarding primes through 41 except 7 and 23 hit every omitted site and no marked site. For primes 7,23,43,47,53, build one sorted lift wheel of period W=17,245,193. At any chosen base a, the lookup coordinate is k+aL⁻¹ mod W. Both orientations can therefore reuse the same wheel: the reflected positive class at lift j corresponds to the forward signed index −j−1. The other primes through 1,999 act on the signed lift using exact small-integer arithmetic. Reconstruct each remaining positive start and check a marked strong compositeness witness by exact modular exponentiation. All 2,567 survivors fail; a failed strong test is a deterministic certificate of compositeness, not an assumption that a passed test proves primality.

[Standalone replay and assertion totals](https://github.com/eliottcassidy2000/math/blob/c8c97d217c8587ee06ce5b5c49ca065e2fbd95f0/research/heraclitus-gilbreath-cap-seven-minimum-modulus-height-1e20.js).
