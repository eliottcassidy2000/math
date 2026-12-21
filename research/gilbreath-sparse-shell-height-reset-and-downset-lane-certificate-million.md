# Sparse marked height reset and down-set raw parity certificates on a million prime gaps

Join [Gauss's upper shell](https://github.com/eliottcassidy2000/math/blob/b8eda1d4b425ca734191c5aaedabd382d7f60014/research/gauss-gilbreath-protected-upper-cap-shell.md), [Euler's equality ancestry](https://github.com/eliottcassidy2000/math/blob/8884f2da8735bb5e8e823290bfec1c6d49c845a7/research/euler-gilbreath-shell-equality-ancestry.md), [Shannon's meet-closed decimation bank](https://github.com/eliottcassidy2000/math/blob/31d51e7bf382431de2a92999dd3eb9a213143cd3/research/shannon-gilbreath-meet-closed-decimated-driver-banks.md), and [Euler's extended lane scan](https://github.com/eliottcassidy2000/math/blob/65da5709bf9946072a1be67a279950ae694e24e9/research/euler-gilbreath-million-decimation-lanes-8-16-32.md). We separate a sufficient marked height certificate for generating a binary reset from the subsequent (much cheaper) raw parity wall read. All tests are finite and use the initial 1,048,576 actual half-gaps through 16,290,089.

## 1. Height reset from one additional bit per sparse strict mark

Suppose a row is capped by C and its parity is known (from raw Rule90/Pascal data). A cone which contains any strict seed 0<u<C has apex at most C−1, by the upper-shell theorem (taking d>=1). Therefore if every contiguous length-K+1 interval in a row contains at least one certified strict mark, the entire row K steps down is capped by C−1. This uses just those marks and the cap, not any intermediate integer values or signs.

When C is even, a known odd entry is already strict. Thus find the maximum zero-run length K in that row's parity tape; every K+1 cone contains an odd entry and lowers the cap without any additional height read. When C is odd, a strict mark can be certified with exactly **one extra selected bit** in addition to its known parity. If its parity is even, showing any one of its nonzero higher bits proves it is not0 (parity already excludes C). If its parity is odd, showing a bit which differs from C proves it is not C (parity already excludes0). Here the bit address belongs to the certificate, so we are not claiming that an unknown strict entry can always be discovered in one predetermined bit read.

In particular, for a true unit entry at odd cap C>1 the bit with index v2(C−1) is zero, whereas that bit of C is one. The same single chosen bit certifies every marked unit at that stage, even though the verifier need not assume the row is binary. On this finite input the exact actual row146 is binary, as separately established earlier. This fact is used to *generate* the later marker values from the known actual tape; the new certificate takes the individual observed higher bits as inputs and does NOT take binary row146 as an assumption. It establishes its own (later) binary row from the initial cap77, top parity and sparse marked bits.

For an odd cap step choose a lookdown K. To minimize the number of strict marks covering all length-K+1 windows, greedily choose the rightmost available strict cell in the first uncovered window, then repeat with the first window starting just after that cell. Standard interval hitting exchange proves optimal number for this fixed row and K. The first mark need not be a unit; choose its differing bit from 0 or C according to its actual parity. After each strict-mark step advance K rows and lower the cap once; after each even-cap step advance its parity zero-run length and lower it once. Evolve the parity tape over any advance K by the exact product of shift XORs (one factor for each set bit of K), not by computing all the intermediate rows.

### Exact finite Pareto table, no binary reset given to verifier

Beginning at cap77 at row zero, 38 odd-cap marked steps and 38 even-cap parity-only steps give cap1. Every initial marker was checked strict in the actual input. Later marker values are 1 on the actual tape, so the indicated higher bit is zero; all covering intervals are checked by the greedy algorithm on the actual transported parity tape. The largest even-stage parity zero run is included below.

| odd-step K | independently certified binary reset row | extra marked height bits | largest even parity lookdown |
|---:|---:|---:|---:|
|146|6277|272048|24|
|256|10443|154859|23|
|512|20185|77069|25|
|1024|39629|38171|23|
|2048|78552|18715|27|
|4096|156364|8987|22|

This is a real source of a later reset, using only the cap77 and the named marked observations. A bit is a bit of a specified row value, NOT necessarily a directly readable raw prime-gap bit. Computing it from only raw residues may require comparison-side data. Addresses and known parity are not included in the extra bit count. The reset is later than the actual row146; to obtain a wall certificate for endpoints before it, one needs the earlier finite verification or an independent short-tile certificate. To extend beyond the observed prefix one must show enough strict marks recur on genuine prime data.

As a second exact bridge, with an odd cap C, a cell attaining C has a uniquely determined odd parent which also attains C (its even sibling is zero). Hence it traces to a unique odd ancestor in the supplied starting row. From all odd cells of a target row, set A equal to their bitset and pull it back by A <- (A OR A<<1) AND oldParity at each row. Only the resulting source set can contain witnesses of a surviving C. At cap77 on the million prefix this source register has sizes 411209,315504,209405,127187,50911 after lookdowns1,4,16,64,512 respectively. The sole actual raw half-gap77 is in the lookdown1 and2 source sets but not the lookdown4 set. Thus checking just that named surviving source register for absence of77 supplies cap76 at row4. This alternate certificate is more expensive in raw threshold reads than the sparse interval marks, but is much shallower. It retains the exact ancestry rather than only counting odd cells.

## 2. Decimated raw source banks beyond width32

For the original earlier reset146 used as a verified finite input, use lane L−1 at width L. Its high Pascal parity equals the XOR of each disjoint block of L binary driver parities. Thus each odd group certifies at least one odd driver. Need76 such groups. Exact bit-sliced scan using high transform v<-v XOR (v<<L), initialized with raw parity shifted L, counts group ones, skipping the initial ceil(146/L) groups and requiring each complete block to fit the current endpoint.

| L | largest raw-bit signature | last unresolved endpoint | maximum lookback |
|---:|---:|---:|---:|
|64|225|11789|14400|
|128|233|25924|29824|
|256|223|52282|57088|
|512|226|103359|115712|
|1024|222|215058|227328|
|2048|218|433167|446464|
|4096|222|869986|909312|

Width need not be fixed globally. If the certificate specifies one of L=1,2,4,...,4096 for each endpoint, the largest minimum sufficient raw signature over all candidate widths, for the indicated late intervals, is:

| every endpoint j>= | bits sufficient per endpoint (best of widths) |
|---:|---:|
|309|328|
|840|224|
|2000|208|
|6324|188|
|10000|184|
|50000|172|
|100000|169|
|250000|165|
|900000|162|

The selection is a finite data-dependent certificate: the verifier receives the chosen width and length and reads that bank only. It is not an online guarantee for finding the best lane without seeing the other data. Every complete group parity is a robust lower bound, so the certificate remains sound without the omitted parity bits.

## 3. Nonconsecutive raw read ideals reduce the late bank to 160 bits

The consecutive high-address prefix can be replaced by *any down-set* I in the binary subset lattice. To determine a high-address Pascal report y_r for r in I, it suffices to read the raw lane bits x_k for k in I because every submask of r belongs to I. Conversely, for a set of named reports the union of their submask ideals is necessary if arbitrary raw bits are queried individually and every report must be identified: unmeasured source bit k flips a report containing k.

We seek 76 odd group parities on a down-set, not all consecutive reports. Let S(m) be the sum of odd group reports at submasks r of m which lie beyond the reset. For two principal ideals generated by m,n, their exact union read count and one count are respectively
  2^popcount(m)+2^popcount(n)−2^popcount(m AND n)
  S(m)+S(n)−S(m AND n).
If the high address uses 9 bits, a 7-bit mask and a 6-bit mask sharing five ones give a 160-read ideal. Four 6-bit masks sharing a common 5-bit mask also give a 160-read star ideal. This is a discrete Ferrers/Young boundary in the raw address poset, rather than a contiguous window of fixed length.

At width256, consider all endpoints j>=131072, so all 512 high addresses fit and only group address0 is before the reset. Exact bit-sliced lower subset zeta sums show:
- some principal 7-bit mask (128 raw reads) succeeds at 230,560 of 917,504 endpoints;
- allowing any of the 1,512 rank7/rank6 pairs with five common ones gives a <=160-read certificate at 917,363 endpoints, all but141;
- allowing a union of two rank7 ideals sharing six bits (192 reads) certifies every endpoint already at this single width.
Of the 141 failures at 160, one is repaired by the four-petal star at width256 and the remaining 140 by a <=160-read ideal at width128. Thus **every endpoint j>=131072 has a certificate on at most160 raw parity bits**, using just these two widths and the indicated ideal shapes. The maximum physical lookback is131072. Only the two masks or star center and width, plus the raw bits themselves, need be supplied to verify each certificate. This is not an assertion that arbitrary unknown data can be queried adaptively within160 physical reads.

A separate 128-read test allowing a rank7 ideal or a three-petal rank6 star, and choosing among widths 8,16,32,64,128,256,512,1024 as feasible, covers all but33,476 of those 917,504 endpoints. This shows exactly why the 128 budget is not automatically guaranteed by the extra shape; the 160 construction is the verified improvement.

Replay: for each eligible endpoint block pack raw parity into bits. At width L, advance v by v XOR v<<L and extract the group read for r=0,...,511. Set groups before ceil(146/L) to zero. Compute S(m) by the lower subset-zeta transform (ordinary integer sums) over the 512 addresses using bit-plane full-adders across all endpoints of the block. Compare the formulas above with76; for the small failed set scalar evaluation confirms the star and alternative-width repairs. For a chosen star with common mask c and distinct petals c|b_i, the sum is sum_i S(c|b_i)−(t−1)S(c), with t petals. The same formula gives its read count.

## 4. The gluing constraint

The 160-bit banks rely on the early binary row146. The 8987-mark height reset is later, so these figures cannot simply be combined without aligning the band to its own reset depth. The useful general result is two independent compilers, each carrying its exact marked coordinates: sparse strict bits lower a cap at named rows; meet-closed raw address ideals certify disjoint driver parities after the resulting reset. For a later certified reset choose larger L or omit earlier high addresses; no height information is imported from an unrelated row. The appropriate next step is a single aligned certificate using both, and then actual-prime information guaranteeing the strict marks and driver ones recur across arbitrarily large prefixes.
