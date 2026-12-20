# Registered near-Euler heat census through two billion

Extend [Neményi’s rank-16 exact-histogram witness and replay](https://github.com/eliottcassidy2000/math/blob/de64a84a40e517ec4b17202a3fff979fab8093e8/research/nemenyi-gilbreath-matched-exact-euler-histogram-rank16-heat.md). Rank zero is odd prime 3. Each panel uses 40 consecutive odd primes and the same 32 labeled readings. A panel is hot if its final integer half-gap apex is greater than 1.

Through terminal prime **2,000,000,000**, there are **6,085 two-doubled panels**, of which **300 are hot**. None of the hot and cold two-doubled panels shares both 8-bit endpoint words, starting rank mod 32, and first-prime residue mod 16. This is before adding the exact defect-label sets.

Among all panels with at most two missing labels, there are **7,886 distinct ordered 40-prime mod-4 words**. None occurs both hot and cold in this census. This does not claim an infinite obstruction, and the already published pair with weaker registration remains valid.

## Reproduce from the pinned replay

Set the replay bound to 2,000,000,000, leaving the sieve and 32-label histogram unchanged. Keep each panel's running 40-bit word with a 32-bit low part and 8-bit high part: at each new prime, update high to ((high<<1)|(low>>>31))&255 and low to (low<<1)|((p>>>1)&1). Allow all windows with at least 30 distinct labels into the full-word table, before the original two-doubled filter; label a panel hot by its exact absolute-difference fold. Use the key (high,low), then store the bitwise OR of 1 for cold and 2 for hot across repeated keys. The table has 7,886 keys and no value 3. For the two-doubled subset, use exactly 30 distinct labels and no triples; the unchanged rank-32/residue-16 registration gives no value 3 either. Integer fold and index convention are unchanged from the pinned replay. A segmented odd sieve with one-million-odd-integer blocks is sufficient, keeping only the last 64 prime positions and last 32 labels.
