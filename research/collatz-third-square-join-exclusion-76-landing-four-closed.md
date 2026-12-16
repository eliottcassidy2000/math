# Third fixed-pair square join excluded through 76 inverses

The genuine fixed (32,32) Collatz pair has no third fresh square join from a smaller positive source on its initial repeated 110 ascent through inverse length **76**, for every k≥7. There is no table-seam condition. The [75-step certificate](https://github.com/eliottcassidy2000/math/blob/cae48f235beaf26b21a727bd04732886a7e1688f/research/collatz-third-square-join-exclusion-75-shared-suffix-and-pell-state.md) handles all smaller lengths, and the [76-step complement by Kaczynski](https://github.com/eliottcassidy2000/math/blob/2e9cad8c0ac5059a2fbfddba97b88f714284c7a3/research/collatz-third-join-exclusion-76-away-from-landing-four.md) handles every landing except 4 at the new length. Only landing 4 at exact length 76 is new here.

Use the earlier three-file independent replay unchanged, replacing `./early_native 72 75` by `./early_native 76 76`. Its fixed nine-bit square-acceptance automaton again optimizes the height over one and the same suffix. Every allowed reverse word for an actual join must survive it, the marked ternary congruence and all subsequent tests. The numeric range remains safe: for L≤76 the negative offset magnitude satisfies C≤d·2^L+3^L−2^L and `co` is C+d·3^h, with d≤10 and h≤L; the maximum fits unsigned 128-bit arithmetic. The exact dyadic test retains any case whose bit width is too large for that representation. Overall slope exactly one would require L=j, which cannot occur at these first-block sites.

| Landing | Full dyadic passes | Cheap prime bank | With small ternary phase | After shared anchor/pair | After last veto |
|---:|---:|---:|---:|---:|---:|
|4|477,055,379|8,782,623|37,904|3|0|
|5 (independent check)|3,254|74|0|0|0|

The three final tape records are below, in veto order 3457, 3457, 3583. At each veto the same full Pell exponent classes, obtained by CRT from the original integrality, dyadic and full tape-specific ternary classes, are carried forward across the prime reads. The combined gate through 10,002 leaves no open tape. The dyadic, ternary and ordinary-prime checks apply to marked and unmarked seeds alike.

```text
4 76 49 -2262052085245847425639467 0011100011111110000110110110110110101111011011110111010110110110101110010111 7 8501144209826360031248913 -3937147389860170132770048
4 76 49 -1697755171227636316000383 0011100011111110000110110110110110101111111100110010010101011111011111101011 7 8501144209826360031248913 -3372850475841959023130964
4 76 49 -1986666644120568792996735 0011101011111110001011011011011000100111100110101111110011011111011011101011 7 8501144209826360031248913 -3661761948734891500127316
```

This is a finite horizon exclusion on one fixed pair and one ascent. It is not a proof of Collatz descent or a bound on joins at other landings or on other seeds.
