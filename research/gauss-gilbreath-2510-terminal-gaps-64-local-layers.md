# Retracted equal-quota replay

The originally reported 2,510 figure is **not a certificate**. The original program paired adjacent natural-residue leaves where the Pascal minimizer must pair opposite halves first, and it applied the factors of the local baseline polynomial by ascending in-place updates where descending updates are required. Both can overstate a guaranteed count.

For example, at distance 5 the valid baseline 000001111 has true minimum charge 1, but the natural-order heap gives 2. At distance 1 and source 100 the two allowed reports are 0111 and 1000, so guaranteed charge is 1; the ascending factor update gives an incorrect value.

Use [Neményi's independent 2,780-gap certificate](./nemenyi-gilbreath-2780-uneven-terminal-height-quotas.md) for the valid anchored result. The [suffix-charge inequality](./gauss-gilbreath-suffix-charge-overlapping-height-ledger.md) and [Mersenne path decoder](./gauss-gilbreath-mersenne-distance-parallel-path-charge.md) do not rely on this replay.

## Corrected comparison, using the independent packed C++ replay

I ran the exact published C++ program from the independent 2,780-gap note with arguments `-32 -64 -128`, using its validated opposite-half minimization and no local baseline polynomial. It reproduced the published 32-layer control and returned:

| Almost equal cap drops | Actual certified width | Permanently binary depth of last column |
|---:|---:|---:|
| 32, quota 256 except final 255 | 2,450 | 4,691,686 |
| 64, quota 128 except final 127 | 2,693 | 4,691,424 |
| 128, quota 64 except final 63 | 2,780 | 4,690,137 |

At 64 layers, columns 64, 1,024 and 2,048 finish at 46,044; 940,386; and 2,910,339. At 128 layers they finish at 41,236; 838,142; and 2,707,007. The 128-layer plan attains the same width as the published uneven 118-layer plan, but gives 2,382 rows of margin instead of 96. Both certify the original prime-2 wall with zero appended reads, and the same eight normalized apex parities follow because the established width is identical.

These are corrected replay outcomes, not validation of any claim from the original invalid program.
