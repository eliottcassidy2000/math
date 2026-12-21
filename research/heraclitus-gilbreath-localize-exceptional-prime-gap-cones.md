# Certify a deep Gilbreath cap drop by isolating exceptional source gaps

[Lagrange's corrected note](https://github.com/eliottcassidy2000/math/blob/82d14074ca6bd5003b799d0f4667638a9be122f4/research/lagrange-gilbreath-zero-tail-reads-and-deep-shell-marks.md) keeps the zero-tail seam but withdraws the drop from 77 to 63 based on one deep mark per window. Gauss's shell bound uses the **minimum** distance of all strict seeds, not one favored seed. For example the cap-77 window (0,65,64,63) includes an eligible deep-mark value 63 but folds as (65,1,1) → (64,0) → 64. A genuinely deeper finite cap is possible, but it needs different observations.

## Patch the exceptional cones

Let the desired cap be B. Measure exactly the raw half-gaps in chosen disjoint patches, including their consecutive-prime indexing. Verify that every raw half-gap outside the patches is at most B using the [sparse prime witness cover](https://github.com/eliottcassidy2000/math/blob/de69cae4eed7dd0e59477987c21199fde8a5a3ad/research/gilbreath-aligned-variable-height-cap-prime-witness-cover-million.md): on each complementary interval, supply prime endpoints and enough intermediate prime witnesses that jumps are at most 2B. These do not have to be consecutive. The theorem uses no parity observations for this height drop.

Inside the exact patches, find every actual source gap >B. For a claimed target depth r, require each such address i to have its radius-r padding [i−r,i+r] in the same exact patch (clip to the panel endpoints if needed). Every length-(r+1) dependency window touching i then lies in that patch. Recompute its target apex by absolute differences. Any other dependency window consists solely of values in [0,B], and keeps the same cap without an exact read. This proves the row-r cap directly. The guard against an omitted exceptional gap is the prime witness cover, not the previously known full row maximum or a non-extreme-bit inference.

## Finite replay on the million half-gaps

Sieve the consecutive odd primes 3 through 16,290,089. The table lists the first actual row reaching each target, as separately identified by full integer propagation, then independently certifies the same cap by the sparse patch rule. Interior chain primes exclude the patch endpoints and the two already named panel endpoints; exact gap reads must still justify adjacency within the patches. Counts for the caps/rows are separate options, not a sum.

| Target B | Depth r | Exceptional source gaps | Exact gap reads in patches | Largest recomputed patch apex | Interior prime witnesses outside patches |
|---:|---:|---:|---:|---:|---:|
| 72 | 3 | 8 | 56 | 72 | 123,247 |
| 70 | 6 | 11 | 143 | 70 | 127,424 |
| 68 | 10 | 21 | 441 | 67 | 132,177 |
| 66 | 11 | 30 | 690 | 66 | 135,253 |
| 64 | 13 | 42 | 1,134 | 64 | 140,736 |
| 63 | 15 | 46 | 1,426 | 63 | 142,116 |

For cap 63, 46 disjoint patches of 31 exact gaps suffice. Checking their 736 padded depth-15 apices gave maximum 63. The remaining intervals contained no jump larger than 126 in their verified prime chains. With p_0=3 and a_i=(p_(i+1)−p_i)/2, the exceptional gap addresses are:
```
104069, 118503, 149687, 271741, 273411, 278830, 325850, 381993, 405703, 415067, 436610, 474027, 491235, 515908, 523607, 539870, 566212, 597309, 620344, 652932, 674300, 681368, 685901, 730674, 733586, 738180, 744811, 757411, 758558, 786920, 817224, 831132, 837658, 838258, 870346, 887311, 894187, 910186, 915371, 925060, 941551, 966237, 983013, 997134, 1009501, 1022441
```

To replay, form the list E of indices with a_i>B using a sieve, take the interval union of [i−r,i+r] for i in E, and propagate the integer differences r times independently on each merged patch. For consecutive exact patch endpoints p_l,p_u, and before the first and after the last patch, greedily build each required complementary chain from its left endpoint, always taking the farthest available prime within 2B and at or before the right endpoint. Do not charge that last right endpoint as an extra primality witness, since its primality is already supplied by the exact patch or panel endpoint. The recorded chain for cap63 uses 142,163 total jumps across 47 complementary intervals, hence 142,116 interior witnesses. This counting convention keeps the two measurement types distinct.

This is a sound replacement for the **local finite cap drop**, not a repair at the same 13,428-bit price. It trades sparse exact gap data and arithmetic witnesses for a certified early height reduction. It does not prove a binary reset, a uniformly sparse exception set, or the conjecture.
