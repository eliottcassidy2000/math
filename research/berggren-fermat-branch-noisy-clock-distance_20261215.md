# Exact noisy repair of the Fermat-spine volume branch

**PROVED.** The [single-clock repair](https://github.com/eliottcassidy2000/math/blob/2193fa160b408a1582331ce035183a40c6253c21/research/ramanujan_fermat_spine_volume_modular_one_bit_repair.md) extends to an exact fault-tolerance law. Read the eventual Fermat spine t_s=2^(2^s), s≥1, by any finite collection of the following channels. One channel is one whole report, not separate errors per digit.

- E: a residue t_s mod M whose eventual period is even;
- G: a residue t_s mod M whose eventual period is odd and divisible by 3;
- V: a normalized volume prefix W mod 3^k for k≥2, where W=4t_s(t_s+1)((t_s−1)/3)².
- Other residue and volume channels are allowed, but do not change the minimum.

Write e,g,v for the counts of these types. The exact minimum Hamming distance between the report vectors of opposite branches is
```
δ = e + min(g,v).
```
Thus f arbitrary wrong whole reports and h flagged erasures can be handled for every tail parent iff 2f+h<δ. This uses the two-branch comparison framework from [exact versus noisy trace](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md), with the phase periods determining the two hostile cases.

**Proof.** Each modular residue is a distinct label on its eventual cycle, so it agrees at two indices iff their difference is a multiple of its period. Opposite branches have opposite index parity, so every E report disagrees. The volume mod 9 table has opposite-branch pairs (2,3), (4,5), (1,0) modulo 6; therefore if the difference is divisible by 3, every V disagrees. Otherwise every G disagrees. This yields the lower bound.

Both cases attain their bounds. For the first use an odd difference divisible by 3 and all odd clock periods; only E and V can disagree. The volume mod 3 is constant. For the second, fix any value at the deepest requested volume prefix (use mod 9 if there is none). The inverse has one index of each parity modulo 2·3^(k−1) and they differ modulo 3. By CRT their difference can be made a multiple of every odd clock period coprime to 3, without changing either volume branch at that precision. Now only E and G disagree. Large enough common shifts place both indices on all the eventual cycles. The usual opposite-codeword distance criterion applies separately across the two branches: if 2f+h≥δ, erase h of a closest pair's differing positions (or all if h≥δ), then split the remaining disagreements between the two possibilities. If 2f+h<δ, no pair can explain the same damaged transcript. Recovering the full rung number is not claimed.

**Costed reports.** The proof also gives δ=w(E)+min(w(G),w(V)) for arbitrary nonnegative weights in the distance itself. For an unweighted target distance L and arbitrary nonnegative prices per report, sort prices separately in E,G,V. If buying b direct reports, the cheapest sufficient completion buys max(0,L−b) of each of the other two types. Minimizing the three corresponding prefix sums over b gives the exact procurement cost.

**Replay examples.** The eventual periods of moduli 7,11,29,43,113 are 2,4,3,3,3. Pair all even with all odd indices in a common period, beginning after all transients. With moduli 7,11,29,43 and volume mod 9 the period is 12 and δ=3. With only 29,43 and volume mod 9 the period is 6 and δ=1: more odd clocks alone do not protect against a bad volume report. With 29,43,113 and separately obtained volume prefixes mod 9,27,81 the period is 54 and δ=3, with no direct parity read. Distinct observations are needed if a single failure can corrupt an entire instrument's outputs; such a shared failure is not a single-report error in this theorem.

## Binary compression of the odd clock

The [three-symbol obstruction](https://github.com/eliottcassidy2000/math/blob/49e830dc33bdc94776db50cbf0fabe93a461446d/research/berggren-odd-period-repair-needs-three-symbols.md) has an exact noisy cost. Replace the G group by b fixed binary reports, each a named function of the same mod-29 phase. Keep e direct even-period reports and v separate nonconstant volume-prefix reports. The best distance is
```
δ_best = e + min(v, floor(2b/3)).
```
For any binary encoding of the three phases, write d for its minimum pair distance. Opposite branches whose index difference is a multiple of 3 still match all b phase reports and disagree on the v volume reports. For every one of the three unordered phase pairs there is a shared volume even at the deepest requested precision: the mod-9 inverse table gives the pair, and every deeper lift of that volume has the same phase pair. CRT allows all direct even-period comparisons, which necessarily disagree. Therefore the distance is exactly e+min(v,d). Each binary coordinate separates either zero or two phase pairs, so the sum of their distances is at most 2b. Allocate the coordinates as evenly as possible to the three singleton tests on the phase set; then the minimum pair distance is b−ceil(b/3)=floor(2b/3), meeting the bound. In particular, with no direct channels, one arbitrary bad report requires three separate good-precision volume reports and at least five binary phase reports (or three ternary phase reports). This bound is for separately vulnerable bit reports; an instrument that corrupts the underlying phase can corrupt all those bits together.
