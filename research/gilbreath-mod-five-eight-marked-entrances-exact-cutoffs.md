# First exact uniform onset for all eight marked prime entrances

For the width-thirteen mod-five tent, prescribe the first prime label u modulo 30, with u a unit. Use the established [six-slope normalized phase table](https://github.com/eliottcassidy2000/math/blob/e3c20963db1bfbf44bbadbb5e0e790404cd1e98d/research/gilbreath-mod-five-marked-entrance-six-slopes.md). The exact onset at which that table's selected template is the **unique** minimum is:

| Entrance u | Strict exceptions | Nonunique but correct values | First scale of permanent uniqueness |
|--:|--:|--:|--:|
| 1 | 62 | 2 | 29,602 |
| 7 | 65 | 4 | 29,173 |
| 11 | 64 | 2 | 41,042 |
| 13 | 71 | 0 | 21,022 |
| 17 | 65 | 4 | 29,173 |
| 19 | 78 | 0 | 69,070 |
| 23 | 76 | 0 | 21,022 |
| 29 | 81 | 0 | 69,070 |

Thus **69,070 is the exact uniform cutoff**. At 69,069, in entrances 19 and 29, word 598 gives span 3,747,744 versus 3,765,762 for the eventual word 155. Every marked least-gap correction has *least* period 15,015, not merely a period dividing that number. The u=1 row agrees with the earlier exact entrance-1 census.

## Certificate by residue families

For a sign word w, let z be its translated shape of sum T. At p=3,5 the permissible minimum gap m is read against the same prescribed u; at p=7,11,13 one may use any first-prime unit class that survives. When p divides s, both readings force m≡0 mod p. All masks are stored as finite residue sets on the same m, rather than choosing an independent m at each prime.

For residue r mod Q=15015, choose the appropriate normalized-phase winner w₀. Its least m₀ and every competing word's least m are independent of the lift s=r+kQ. For any alternate w let Δ=T_w−T_(w₀), necessarily positive by uniqueness of the phase table. A weak competition requires
`sΔ ≤ 13(m₀−m)`.
The gcd lower bound gives the prefilter rΔ≤13(m₀−gcd(r,Q)), writing residues in 1,…,Q. For each survivor the smallest eligible m is found once up to the cap m₀−ceil(rΔ/13). Then arithmetic progression endpoints give **every** competing s in that residue. Merge strict competitors and retain ties only where no strict competitor exists. The last marked exception in every entrance is strict, so the same onset applies to eventual equality of the numerical formula.

To determine primitive period, for each u and each prime p|Q the replay finds a residue where m₀ differs after shifting by Q/p. Any proper divisor period would force one of those shifts to be a period. The [exact replay](https://github.com/eliottcassidy2000/math/blob/6634da6c7263e47b197266339f23f463b7308fb0/research/gilbreath-mod-five-eight-marked-entrances-exact-cutoffs.js) checks the full normalized table, each total above, last competitors, and all forty period witnesses. This extends the [unmarked exact-period calculation](https://github.com/eliottcassidy2000/math/blob/2fdf74ed655e3c0019504d2be5e16eb337a00d80/research/gilbreath-mod-five-exact-eventual-onset-and-wheel-period.md), but none of these wheel calculations asserts an actual consecutive-prime realization.
