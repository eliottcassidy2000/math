# Cap-twelve prime windows: the sharp 165-site wheel and its rook graph

**FINITE-EXACT theorem.** A block of consecutive odd primes with gaps at most twelve has at most **165 prime sites**. The bound is sharp in the all-prime congruence model: up to translation and reversal there are **16 admissible 165-site offset sets**, all of physical span **1066**. They form the rook graph on a 2×8 rectangle under one-site exchange. No 165-site block actually starts at or below **10^33**; this last result needs only residue tests (no pseudoprime test or assumption on prime frequencies). Thus actual starts through that bound have at most 164 sites. Existence of a 165-site block remains conditional.

This lifts the [cap-ten component recursion](https://github.com/eliottcassidy2000/math/blob/9039ef50ee8ac4d08151b8f1f779841e4d5137ac/research/gilbreath_cap_ten_maximum_run_seventy_five_20261214.md) to cap twelve, and separates **the shape of the extremal fiber** from the [earlier cap-twelve height-four cutoff](https://github.com/eliottcassidy2000/math/blob/2fcf8f71038b173797f27d716fb4c05ab43fedb3/research/gilbreath_cap_twelve_height_four_exact_depth_20261214.md). The known cap-twelve binary cutoff addresses a different question. Here the output at the last possible depth is computed for every extremal shape.

## Covering families, with skipping allowed

Divide all differences by two. We work with a sorted integer offset set W of even physical offsets divided by two, with adjacent steps at most six; admissible means that its residues fail to occupy all classes at every odd prime. For the wheel 3,5,7,11,13,17,19, a translation obtained by CRT takes any chosen missing residue at each prime to zero. Thus W embeds in a connected component of the cyclic unit list, split at every gap larger than six. Any subset is permitted, not just consecutive wheel units. The largest such component has 214 sites.

Maintain a family of possible components and discard components smaller than the target k. On a component U saturating an additional prime p, branch over every class r, delete r modulo p, and split again at gaps larger than six. Any admissible W contained in U misses a class r and lies in one of the children for that r. Conversely a terminal component itself passes every screen and remains connected; primes larger than its cardinality cannot be exhausted. Every retained branch is strictly smaller in cardinality when a split is applied. Translation and reversal normalization preserve the exact argument. The replay uses the first saturated prime at each node. At k=165 it visits 47 distinct normalized components and leaves 16, each of size 165; at k=166 it visits 23 and leaves none.

For actual starts greater than 214 each required screen is valid: a covered residue class would force a prime larger than the screening prime to have that prime as a divisor. Starts at or below 214 lie within 3…113 or 127…293, of 29 and 32 prime sites respectively, cut by the next jumps 113→127 and 293→307. The replay checks these by trial division. This handles the small prime-equals-divisor exceptions.

## Two independent holes, not a 16-point coincidence

Put all 16 extremizers in the common orientation chosen by the replay. Their union has 167 sites, their intersection 157. In half-offset coordinates, the ten variable sites split as

```
A = {173,317},  B = {8,38,92,107,210,303,420,492}.
```

Precisely one site of each set is omitted. The union passes every odd prime except 47 and 61. Modulo 47, relative to the common sites, the only missing classes are two classes occupied uniquely by the two A sites. Modulo 61 the only missing classes are eight classes occupied uniquely by the eight B sites. All 16 choices still have gap at most six. This proves the two independent choices algebraically once the union is identified, and explains why omitting two sites from one bank cannot work. Physical offsets are twice the displayed coordinates. With configurations as vertices, changing one retained site for one other changes exactly one of the chosen holes, giving K₂ □ K₈; equivalently the line graph of K₂,₈. This is a genuine incidence dictionary, not an identification with the ordinary tournament isomorphism metagraph.

For the normalized gap array g/2−1, the apex is at depth 163. Exact folding gives apex 1 precisely when **107** is the omitted B site, independently of the A choice. There are two such configurations, adjacent to each other; the other 14 have apex zero. This can also be read from the parity of the half-offsets at indices 0,4,32,36,128,132,160,164, the submasks of 164. Parity alone is not a height certificate; the replay checks actual folded values.

## Excluding all maximal blocks through 10^33

Only the 157 sites in the common intersection are needed. Let x denote the start in the listed orientation and the end in its reflection; require each x+2h or x−2h respectively to avoid the zero residue at every small prime for h in the common intersection. Here x is odd and x≤10^33 in the first case, and x≤10^33+1066 in the second case. Build the exact CRT charts using all odd primes through 89 except 47 and 61. There are 14,400 residues modulo 4145228792526255802345751238465 in each orientation. The table gives the surviving odd candidates above 214:

| Further screen | Listed orientation | Reflection |
|---|---:|---:|
| None | 1,736,932 | 1,736,944 |
| 47 | 74,029 | 73,869 |
| 61 | 9,651 | 9,706 |
| 97 | 727 | 688 |
| 101 | 70 | 76 |
| 103 | 5 | 9 |
| 107 | 1 | 2 |
| 109 | 0 | 0 |

For a true reflected block under consideration every site exceeds 214, since smaller starts are already handled. The filters are necessary conditions only. Their exhaustion makes the bounded result unconditional.

**Sharpness distinction.** Every displayed 165-site set is admissible. For a fixed set, choose one distinct prime larger than the physical span for each skipped odd offset and prescribe that offset to be composite by CRT. No selected site is killed by these new primes. Dickson's conjecture applied to the resulting linear forms then gives a block of consecutive primes with this shape, but the wheel result by itself supplies no actual 165-site block, and a fixed gap cap makes no claim about the unrestricted Gilbreath conjecture.

[Exact replay](https://github.com/eliottcassidy2000/math/blob/ad9004abe59147e8671d44e5e663d75f70353704/04-computation/gilbreath_cap_twelve_165_site_rook_replay_20261214.js).
