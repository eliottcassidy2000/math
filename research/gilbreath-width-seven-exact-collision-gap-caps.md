# Width seven has exact gap caps, not just span caps

Measure widths by number of gaps and sizes in integer half-gap units. Pin the first and last gaps and the total span. Require equal cumulative moments through degree three and a shared complete comparison tape, but different apices.

| Requirement | Least possible largest gap | Number of unordered template pairs at this cap | Least span among them |
|---|---:|---:|---:|
| Ties allowed | 20 | 2 | 70 |
| All signs strict | 35 | 6 | 116 |

At the tied threshold one pair is (0,2,21,27,34,40,59,70) versus (0,2,22,25,36,39,59,70), apices 1 and 7. At the strict threshold a pair is (0,13,30,38,56,67,101,116) versus (0,13,32,35,58,66,101,116), apices 1 and 3. The strict span-113 global minimizers therefore optimize a different objective. These are integer templates; the bounds from the table apply to all actual windows, but attainment as actual primes is not claimed.

Consequently on an ordinary gap-16 extremizer there is no seven-gap cubic-moment/full-tape alias even allowing ties. This also follows from Euclid's observation that seven such half-gaps sum to at most 56, below the global span 63. The exact gap cap shows the same unconditional exclusion for actual odd-prime windows through ordinary cap 38 (or 68 in the strict version), before any wheel information is used.

## Complete reduced enumeration

Enumerate the k−1 internal gaps of the k consecutive free sites in [1,C], normalizing the first site to zero. For raw free list x define u_i=k x_i−Σ_j x_j. Equal moments through k−1 exactly match the centered moments through that order once the sums match. A simultaneous integer recentering to a common sum exists precisely when the two u_0 agree mod k. Keep their internal sign tape as an additional bucket key. Relative placement now has no freedom except common translation. Subtract the combined minimum of the two u lists and divide by k to get free sites U,V with combined first and last sites 0,R. The four remaining positive integers are first gap a, gap b from its endpoint to the combined first free site, gap c from the combined last free site to the penultimate pin, and final gap d. Enforce a,d≤C and b+max(U_0,V_0), c+R−min(U_last,V_last)≤C. Evaluate the full tapes and record the actual cap, not just the enclosing bound. This enumerates every admissible pin placement once per unordered root-shape pair.

For width eight the same exact replay gives **no** equal-four-moment apex collision through half-gap cap 24, with or without ties. A still cheaper internal check through cap 30 finds 56 pairs of distinct centered five-site shapes matching the polynomial and translation data, but none shares its internal tape, so no choice of pins at those caps can remedy the discrepancy. [Exact replay](gilbreath_bounded_gap_moment_census.js). See the [different span optimization](https://github.com/eliottcassidy2000/math/commit/c7118e8c263bdbc4f2529b433fe2e1cd8f7d6767) and [Neményi's fixed width-eight seed optimization](https://github.com/eliottcassidy2000/math/commit/c968de0acd698aeb4b2cf2e58a41ab4ee8acb696).

## Wheel-sharp tied cap and stronger width-eight exclusion

At tied cap 20, the two pairs are reflections, and both sides of both pairs fill mod 3, so even separate prime-wheel admissibility is impossible. At cap **21** the jointly admissible minimum is attained by two reflected pairs. One is
```
0,1,21,27,34,40,60,72
0,1,22,25,36,39,60,72
```
with apices 1 and 7 and union occupancies 2,4,6,7,7 modulo 3,5,7,11,13; higher primes exceed the 12 distinct sites. Hence even allowing ties, on actual odd-prime windows starting above 3 you need a gap of at least **42**. The independently obtained strict cap 35 agrees with [Erdős](https://github.com/eliottcassidy2000/math/commit/51aa7e92fa8f5695b91ac6859075e99f73920d7d), who additionally proved its strict wheel-admissible cap is 55.

For width eight the internal check extends through half-gap cap **40**: 132 distinct pairs of normalized free shapes match centered powers and translation class, and zero match the internal sign tape, even allowing ties. Thus every equal-four-moment/full-tape width-eight collision needs a gap of at least 41 in half-gap units, before any restrictions on the pins. No explicit width-eight cap-41 witness is asserted.
