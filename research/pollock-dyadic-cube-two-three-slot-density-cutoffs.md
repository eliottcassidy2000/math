# Two and three cubes have different sharp thinning thresholds at 2

For any periodic bank of positive indices, two distinct cubes cover every dyadic residue if its density is at least **13/14**. No smaller density threshold works. Three distinct cubes suffice above density **3/4**, and that strict cutoff is sharp. This complements [ternary thinning](https://github.com/eliottcassidy2000/math/blob/f8d998456ffb9e843a44ab7ae0fada4666ff6e71/research/pollock-cubes-sharp-thirty-slots-above-one-third-ternary-density.md); there is no bound here on the actual index sizes.

Modulo Q=2^k, odd indices cube bijectively onto the odd classes (the odd cube difference quotient is odd). The full even output support E consists of zero and the residues of valuation 3j<k with j≥1. Each such stratum is full, by the same odd permutation after dividing by 2^(3j). Thus
```
|E|/Q = 1/Q + sum_(j≥1,3j<k) 2^(−3j−1) > 1/14,
lim_(k→∞) |E|/Q = 1/14.
```
The strict inequality holds because the discarded infinite geometric tail is smaller than 1/Q.

For a thinned bank, let E' be its admitted even output support. If an odd target t is absent from the two-slot sum, its odd output support must avoid t−E'. This costs at least |E'|/Q of index density, because odd cubing is a permutation. For each lost even output there is at least one full index residue class mod Q that must be absent, costing at least (|E|−|E'|)/Q in additional density. The total loss is therefore at least |E|/Q>1/14. At density at least 13/14, even targets also occur because the odd support has more than half the odd coset and meets every reflected translate within it. Sharpness: for a chosen odd t, retain all even indices and delete just the odd classes that cube into t−E. This misses t at a bank density tending up to 13/14. Thus unlike the three-slot cutoff, the two-slot endpoint itself suffices.

Above 3/4 density the admitted odd support has more than half the odd coset, so two odd cubes fill the even coset. Add any admitted even cube for all even targets and any admitted odd cube for all odd targets. There must be both kinds in a bank of that density. At density 3/4 retain all evens and only odd classes 1 and 5 mod 8. A sum of three cubes can be even only with zero or two odd terms. The former gives 0 mod 8, the latter 2 or 6, never 4. Finally each repeated output class in these arguments can be lifted at distinct indices using copies in different periods of the combined bank and cube pattern.
