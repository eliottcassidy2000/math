# Complete noncore-phase obstruction clutter of the depth-31 repair square

Start with the [named repair square](https://github.com/eliottcassidy2000/math/blob/cc98a21c3f25cb1354b5874ad90333f327c2ee9c/research/heraclitus-gilbreath-hub-depth31-two-switch-repair-square.md) and the [167 individually legal additions](https://github.com/eliottcassidy2000/abstract-structures/blob/5ffb175ae9736296e9da552c76d00101705ead5e/abstract-concepts/gilbreath-depth31-repair-square-single-switch-stabilizer.md). Do not select two different additions at the same physical block. The complete inclusion-minimal clutter for loss of a common phase at some noncore guard has **58,954** members:
```
2 switches: 60
3 switches: 114
4 switches: 118
5 switches: 54
11 switches: 26496
12 switches: 17856
13 switches: 14256
```
There are no obstructions of sizes six through ten, and none beyond thirteen. The counts through four reproduce the [previous exact census](https://github.com/eliottcassidy2000/math/blob/b64bd9405350127b07921a17f16b08dcb70a48bc/research/gilbreath-depth31-switch-obstruction-clutter-through-four.md). As there, the global counts are for noncore common phase, not the additional condition that the original core labels hold on every corner.

## A thirteen-way veto with all core labels intact

The anchor union has 5,595 offsets. The following switches (return, block, old→new) each fill exactly one distinct vacancy at 1163:
```
(1,1,0→1) 703      (4,1,0→1) 618      (5,1,0→1) 202
(5,3,0→1) 448      (6,1,0→1) 949      (6,3,0→1) 32
(11,3,0→1) 278     (12,5,0→2) 126     (14,5,0→2) 457
(15,5,0→2) 41      (17,5,0→2) 372     (18,5,0→2) 1119
(27,2,0→1) 788
```
Their union covers the whole field mod 1163 and no other noncore guard is lost. Every proper subset retains a common phase at all noncore guards. The original four core-label patterns remain exactly correct at every corner of the enlarged box, including when analyzing all thirteen switches. To check labels, fix an original corner and a core prime and take the OR of the unchanged offset residue masks. Each new switch then contributes one of two exact masks according to its chosen value. Branch over the thirteen choices; if even the union of both alternatives at every remaining switch cannot cover the field, coverage is false on the whole branch; if the intersection of the alternatives at every remaining switch already completes coverage, it is true on the whole branch. Otherwise split on the next switch. This proves preservation for all 32,768 corners without averaging.

## Exhaustive noncore enumeration

Each of 167 switches adds at most nine offsets to the anchor. Even allowing all simultaneously yields at most 5,595+167·9=7,098 offsets, so no guard above that can matter. Below 5582 use the individual depth-31 permissive bank, excluding the three core primes; above it take all primes through the automatic union bound. For each prime keep the missing-residue set and the subset filled by each switch. Discard a prime if even the union of all switches fails to fill it; exactly 24 guards survive this screen, and all have at most thirteen vacancies. Any minimal cover has a private residue for each member, so no minimal obstruction can exceed thirteen.

For each remaining guard run a finite search on the missing residues. At a set of chosen switches, abandon the branch if any chosen switch has no currently private residue (adding switches cannot restore privacy). Otherwise branch on an uncovered residue with the fewest eligible covering switches, retaining the one-switch-per-block rule. Any minimal cover contains a choice on every such branch and none of its prefixes can be pruned for lack of privacy. Deduplicate sorted switch IDs, then process the union of per-prime minimal covers in increasing size, suppressing any set containing a previously retained obstruction. A trie on sorted labels implements that last subset query. There are gaps in the final size spectrum because the larger surviving guards require many almost-independent vacancies, not because the search jumps from size five to size eleven.

This is the same named set-cover principle as the [hub window-loss transversals](https://github.com/eliottcassidy2000/math/blob/946af243699e7a71906a5e8a76455c873535ff16/research/gilbreath-hub-window-loss-transversals-and-eighteen-return.md), with vacancies in one field rather than guard primes. It is a finite wheel result, not a prime-run or Gilbreath proof.
