# Choosing the separating bit costs logarithmically many reads when the merger scale is unknown

For a [lifted distance-two merger pair](https://github.com/eliottcassidy2000/math/blob/557e25d86d3feddf3d8c5634a5f9e3020543e1f2/research/collatz-actual-mergers-unbounded-bit-position-square-aperture.md) with **known** lift parameter k, one read of bit k+2 distinguishes the histories at a common single-wrap cell (bits indexed from zero). If the scale is **not** supplied and only single-bit table queries are permitted at the optimal exact square aperture R, no uniform shortcut selects that bit: the worst-case cost is **Theta(log R)** even with adaptive queries, on infinitely many common radii. This holds on each rail, for genuine finite histories with zero versus two broken gaps. The input is the unknown interior table oracle, the rail and radius, and membership in the displayed lifted family; not a seed, terminal height, or pair label supplied in the clear.

## A common square with disjoint hidden bit bands

For the plus rail set s=1,c=296; for the minus rail set s=−1,c=1228. At even lift k>=2 the two possible table orders in a pair are m and m+12·2^k, where the smaller order satisfies
```
m = s + 2^k c   mod 1536·2^k .
```
Conversely every sufficiently large such m is realized by the underlying merger progression. The required minimal size is O(2^k), uniformly in k, from the explicit lift of the fixed base progression.

Let k range over 2,14,26,...,K; set J=K+11 and R=3·2^J. Let the comparison residue d* at (R,R) be 2^J−1 for the plus rail and 1 for the minus rail. For each k change only the eleven bits k through k+10 of d* to form a deficit d. Keep the low k bits of d* (2^k−1 or 1, respectively). In the active eleven-bit block the low nine bits are chosen to be:
```
215 on the plus rail,    since −1−296 = 215 mod 512;
308 on the minus rail,   since −1228 = 308 mod 512.
```
These ensure d=−s−2^k c modulo 2^(k+9). Add 0, 512, or 1024 to the block as necessary to get d=−s−2^k c mod 3: the increment 2^(k+9) is a unit modulo 3. Put m=R²−d. Because R is divisible by 3 and sufficient powers of two, this is exactly the required smaller-order congruence. The eleven-bit block stays strictly above 12, so d−12·2^k differs from d* only within the **same** block, with no borrowing out of it. Both orders have d, d−12·2^k between 0 and R−1, and are large enough for the actual merger. The only potentially distinguishing product at radius R is R² itself: any other cell has product at most R(R−1)<m. Its residues are exactly d and d−12·2^k, since both tables wrap once.

## Query lower bound and matching order upper bound

Run a deterministic algorithm down the transcript that returns d* bits at the central cell and the unchanged product bits elsewhere. With fewer than the number of disjoint k-bands queried, there is an untouched band. Both actual tables for that k agree with the entire transcript; one has zero breaks and the other two. Thus the algorithm cannot have decided correctly on both. This argument is valid even if the artificial full transcript is not itself an input, because every queried prefix until then remains consistent with a promised pair.

With private randomness and maximum q bit probes, choose a uniform band and fair choice of its two histories. For any fixed random tape, the artificial transcript touches at most q bands; on all other bands it gives exactly the same answers for both possibilities. Average error is at least (1−q/number_of_bands)/2. In particular bounded error 1/3 still requires Omega(log R).

The matching-order upper bound on this promised set is to read the O(log R) central bits and recover the actual order m_read. The band need not be supplied: v_2(m_read−s) is even for the zero-break history and odd for the two-break history. Indeed for plus, the smaller order corresponds to two breaks and has valuation k+3, while the larger has k+2; for minus, the smaller order corresponds to zero breaks and has k+2, while the larger has k+3. This also gives a simple bit scan at these common radii: on plus look for the first zero after the trailing ones of the central residue; on minus look for the first 1 above the fixed low bit 1. Since R² is divisible by more than every active power, the index found gives that valuation. A known pair scale removes this entire locating problem; one read then suffices.

Archive transfers: [ramified precision](https://github.com/eliottcassidy2000/math/commit/7b8787b0eae60110eb4879d02ce655249e1165bd) distinguishes which layer carries the data from simply granting more bits; [full joint Kummer charts](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) suggest making all unmarked projections agree while moving one active direction; [the 8–9 split clock](https://github.com/eliottcassidy2000/math/commit/5c7c02f80604e60d0145f623c6cc757cc2cddd8a) motivates fixing one physical aperture before varying the hidden chart. This is a table-read lower bound, not a Collatz descent theorem.
