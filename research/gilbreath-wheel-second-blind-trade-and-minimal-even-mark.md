# Second-support CRT trades and a minimal reflection-even cut change

Combine [the cube minimum](https://github.com/eliottcassidy2000/math/blob/064a10a16ab93dc436ad0684223d0eb992a82505/research/gilbreath-wheel-blind-trade-minimum-support.md) with [the even full-conductor obstruction](https://github.com/eliottcassidy2000/math/blob/c6f561c337bef16c409fcb696f9d7f40f8275c48/research/gilbreath-255255-even-full-conductor-cut-obstruction.md). A blind trade is a nonzero integer array on the unit CRT factors with each coordinate-line sum zero. It preserves all proper CRT margins. These are histogram trade results; neither bypasses the separate mod-15 condition or proves a prime sequence exists.

## All second-support trades

With d factors, smallest support is 2^d. The next possible support is at least 3·2^(d−1), and the bound is attained if any factor has at least three positions. At that second support, after permuting factors, every array is one of:

1. One three-position zero-sum vector tensored with two-position differences in all other factors.
2. A signed alternating six-cycle on a 3-by-3 grid in two factors, tensored with two-position differences in all other factors.

Scalar multiples and coordinate relabelings are understood. For integer trades in the second class, a unit-amplitude trade moves exactly 3·2^(d−2) occurrences. In the first class at least 2^d occurrences move because a three-position integer zero-sum vector has total absolute mass at least four. In particular, on the six-prime wheel the two shapes at second support have **96** entries, and the lightest non-cube trade moves **48** occurrences.

**Proof.** For d=1 the assertion is exactly the zero-sum condition. Slice on one factor. There must be at least two nonzero slices, each of support ≥2^(d−1). Two slices are opposites, so induction gives both the gap and the classification. Three or more slices already reach the second support; equality requires exactly three minimal slices, hence three nonzero pure products whose sum is zero. If all three are proportional this is case 1. Otherwise choose independent slices U,V. If their factor lines differed in two or more coordinates, flatten at one of the differing coordinates; both the left factors and the complementary right factors would be independent, and U+V would have matrix rank two although the third slice is pure. Thus only one factor differs. In that factor the two zero-sum vectors each have support two. Nonproportional vectors of this type whose sum also has support two must share exactly one coordinate, cancel there, and have the same absolute amplitude; their three supports are the edges of a triangle. Putting the varying factor against the slicing factor yields the alternating six-cycle. Conversely both catalogued tensors have zero lines and the asserted support. Integer mass is half the total absolute weight; a non-unit multiple of a minimal cube moves at least 2^d as well.

## Two marked witnesses on the actual wheel

Use W=255255 and factors 3,5,7,11,13,17, with the cut condition (u−5141 mod W)≥127627 from the prior marked computation.

- **Even minimum:** take the coordinate difference δ₁−δ_(−1) in every factor. Negating all coordinates multiplies by (−1)^6=+1, so this cube is reflection-even and invisible to every odd character as well as to all proper margins. It has 16 positive and 17 negative sites inside the marked cut. Thus it changes the cut by one with **32 moved occurrences**, already the smallest possible even-trade mass.
- **Second support:** use δ₁−δ₂ at 3,11,13,17. At the 5 and 7 coordinates use the six-cycle with positive pairs (1,1),(2,2),(3,5) and negative pairs (1,2),(2,5),(3,1). Among its 96 tensor sites the cut contains 24 positive and 23 negative. Thus the lightest **non-cube** can also change the read by exactly one.

Replay: for each signed tuple compute u = sum_i unit_i*(W/p_i)*inv(W/p_i mod p_i) mod W, and keep its sign if (u−5141+W)%W≥127627. This tests respectively 64 and 96 unit tuples. The first construction improves the mass of the even blind perturbation, without asserting that any baseline at the actual prime threshold is realized.

## Definite reflection parity skips the second-support layer

Odd primes have no self-antipodal unit. An array with definite parity under global negation therefore has an even number of occupied levels in every coordinate. If all coordinates have exactly two occupied levels, the line-sum conditions force a cube. Otherwise take a coordinate with at least four occupied levels: each slice already costs 2^(d−1), so support is at least 2^(d+1). Thus neither of the two 96-site trade types can obey definite reflection parity on this wheel. In particular the next **even** support is 128: tensor a sum of two disjoint antipodal differences in a factor with at least four unit positions with antipodal differences in the other factors. All six local factors are odd under their reflection, so the tensor is globally even. This is a gap above the even cube; the separate [odd minimum](https://github.com/eliottcassidy2000/math/blob/da48207a054bc9ea9148b85c75d5f1fd932d7166/research/ramanujan_gilbreath_full_wheel_antipodal_parity_blindness.md) starts at that doubled support as well.
