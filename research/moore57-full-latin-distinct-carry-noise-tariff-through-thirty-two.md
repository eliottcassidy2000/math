# Exact noisy carry budgets with distinct positions in the full Latin chart

For the six unknown direction bits of the full 6-by-12 Latin chart with known owner pairs, the fixed pooled-carry distance tariff stays **exactly 6d distinct grid positions for every 2≤d≤32**. Larger distance is impossible, even with the whole bank of informative positions. Thus the usual guarantee with e wrong bits and s erasures applies exactly when 2e+s+1≤32, with the stated number of positions for distance at least two. This answers the distinct-position version of [the repeated-read tariff](https://github.com/eliottcassidy2000/math/blob/3930e3dceff9b2aa57b0d28cd31ce70f02a99c12/research/moore57-latin-carry-one-fault-sharp-eighteen.md); the result concerns this abstract chart, not a Moore completion.

## Logical edges and physical capacity

There are two bits per bundle, each carried by a matched pair of opposite packets (as in [named Latin decoding](https://github.com/eliottcassidy2000/math/blob/d7d07d8e803054d0be5823cb5ba380b471ec0666/research/moore57-six-by-twelve-latin-carry-exact-seven-four-reads.md)). The logical carry queries are ANDs of two literals from different bundles. Thus their graph is K2,2,2. For any logical edge and any of its four literal patterns there are exactly four distinct physical positions in the full Latin chart: choose one of the two packets carrying each bit, then take their unique common triple. The star labels needed for the literal pattern are determined. Different edges, patterns or packet choices use different positions.

For states differing only in bit i, a query incident to i changes if and only if its partner literal is true. Averaged over the other bits, precisely half the incident queries change. Distance at least d therefore requires incident count at least 2d at each of the six vertices, so at least 6d total. Each vertex is incident to just 4·4·4=64 distinct informative positions, so no distinct bank can reach distance over 32.

## Pack literal pairs without reusing a position

An edge with sign + means query 00 and 11; sign − means query 01 and 10. Each signed edge uses two positions. If a pair of states differs at exactly one endpoint of that edge, exactly one answer changes; if both endpoints differ, either zero or two answers change. For a signed cycle with an odd number of − edges, a complete reversal changes at least two answers, because to make all answers invariant the literal parity would have to alternate with inconsistent sign around the cycle. Any nontrivial proper subset of flipped bits crosses at least two cycle edges. Thus a signed Hamilton cycle of odd sign supplies distance two.

Use the bundle groups {0,1},{2,3},{4,5}. The two edge-disjoint Hamilton cycles
```
0-2-1-5-3-4-0
0-3-1-4-2-5-0
```
partition K2,2,2. On either cycle choose a sign pattern with exactly one negative edge, and also its sign-complement; each has odd sign, as the cycle has even length. Take four copies of each pattern using distinct physical positions. This gives 16 two-distance banks and uses exactly four positions per literal pattern on each logical edge. Any d/2 of these banks give the required 6d positions for even d.

For odd distance, reserve the triangular prism with triangles (0,2,4) and (1,3,5), joined by 0-3, 2-5, 4-1. Give every prism edge sign +. Any proper nonempty flipped set crosses at least three edges (the prism has edge connectivity three); a complete reversal changes at least two answers on each odd triangle, hence at least four. The prism gives distance three for 18 queries. Each of the two Hamilton cycles contains an edge **outside** the prism: take 1-2 and 0-5 respectively as their sole negative edges. Remove one copy of each chosen (not complemented) pattern. That frees a + slot at every prism edge. We can now use the prism and any k≤14 remaining two-distance banks with no physical collision. This gives distance 3+2k and exactly 18+12k positions, up to d=31.

Three archive moves: [capacity-one windows](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-phase-quotient/window-pairs-versus-capacity-one-matching.md) for booking actual query positions, [ordered cycle localization](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ordered-pooled-boundaries-and-weighted-cycle-localization.md) for the cut charge, and [the marked missing-bit lattice](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/moore57-three-degree-only-erasures-nine-per-pooled-shore.md) for keeping physical multiplicity distinct from repeated logical queries.

## Punctured charts: distance 48 or 56 with distinct positions

For the three-bit model with m=12 or m=14 exceptional anchors, every literal pattern on a fixed pair of bits has exactly m physical positions (one per triple). The [cube lower bound](https://github.com/eliottcassidy2000/math/blob/7ff8129d0f75af44e153bc155a705c54098887f3/research/moore57-six-star-latin-noisy-fixed-carry-budgets.md) remains 3d+(d mod 2). Each bit is incident to only 8m distinct informative positions, so d>4m is impossible by averaging over its partner states.

For even d=2f, give each of the three two-by-two literal tables slice total f, placing ceil(f/2) copies on each diagonal entry and floor(f/2) on each off-diagonal entry. Adjacent-state distance is 2f; nonadjacent distance is the degree sum. At d=2 the six diagonal tests have distance two directly, and for d≥4 the degree sum is at least 6 floor(f/2)≥2f (also at f=3 with equality). For odd d=2f+1 use the same balanced tables with slice totals f,f+1,f+1, as in the linked cube proof. All chosen multiplicities are ≤m whenever d≤4m, including the largest odd case. So these are realizable by distinct anchors, not by repeats. This proves the exact punctured tariffs up to distance 48 or 56 respectively.
