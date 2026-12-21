# An aligned recursive height-and-parity certificate for the million-gap prefix

The [sparse shell height reset and down-set lane result](https://github.com/eliottcassidy2000/math/blob/6537c92266c925ee951bf1a0ad6d105ed333c4f4/research/gilbreath-sparse-shell-height-reset-and-downset-lane-certificate-million.md) deliberately did not identify its later reset with the actual early reset146 used for the 160-read lane bank. Here we close that gap in the finite model by building a recursive prefix certificate which uses each sparse height reset at its *own* named depth.

## Common certificate inputs and exact inductive logic

Fix a top half-gap tape of length N with known global cap C=77, known raw parity tape, and individual observed higher bits at named row/cell addresses. No binary reset row is supplied to the verifier. From one prefix of length n, take K=floor(n/D), using a fixed scaling divisor D, whenever K>=146 in this actual test. Generate a sparse shell reset R(n) for that prefix:
- at every odd cap, greedily mark strict entries so that all length-K+1 intervals hit a mark. A known parity and one higher bit distinguishing the entry from the same-parity extreme suffice. Lower cap by one after K rows;
- at every even cap, lower by one after the maximum zero-run length of the transported parity row. Every such cone contains an odd strict seed.
Iterate until cap1. The hypothesis needed by the verifier is the supplied global cap and the selected bits, not the actual binary row146 of this prefix. On the true tape the separately computed actual row146 is used only to generate valid observed bits at the later marked addresses. The proof of cap1 then follows inductively from the shell lemma.

For every endpoint j in the prefix, test the driver's binary suffix by the addressed Pascal parity count. Start at exactly R(n), the reset proved for *this* prefix, not 146. The incoming value is bounded by C, so 76 odd driver values suffice; all later drivers stay binary. Take the last endpoint j which has not passed this test (we test at most 512 driver rows after reset). A smaller prefix of length j+1, if already certified through its wall, implies that the entire n-prefix wall is correct by induction on appended gaps. There is no need for a driver to descend below the cap before that suffix, and no full reverse-completeness hypothesis.

Repeat on the smaller prefix until K<146; at the last small prefix verify the wall directly from raw gaps. The same top cap77 remains valid for all nested prefixes, no progressively guessed actual maxima are assumed. Measurements could in principle be deduplicated between levels; the counts below use their simple sums.

## Exact certificate on the first 1,048,576 half-gaps from prime3

For D=96 the nested certificate is:

| prefix n | odd lookdown K | certified binary row R | height marks | last unresolved j | latest signature length among certified j |
|---:|---:|---:|---:|---:|---:|
|1048576|10922|415755|2910|415948|415978|
|415949|4332|165295|2910|165461|165514|
|165462|1723|66087|2910|66255|66299|
|66256|690|26798|2908|26972|27014|
|26973|280|11170|2899|11326|11389|

Total **14,537 additional named height bits**, entire known top parity tape, the single shared cap77, and direct verification of the initial **11,327 half-gaps** (through prime120331). The direct early wall check has no failure. Work back up the five nested prefixes above using the original raw parity tape and each prefix's own shell reset. Every remaining endpoint in the million prefix is then certified through prime16,290,089. In particular no full binary reset row is part of the verifier input.

Other exact tradeoffs:
| D | nested levels | total marked height bits | directly verified initial half-gaps |
|---:|---:|---:|---:|
|64|10|16887|7275|
|96|5|14537|11327|
|128|4|16489|9128|
|160|3|16035|14965|

All four direct base prefixes were checked exactly, including the initial raw prime-2 gap1 and all leading absolute differences. Each is an independently valid finite certificate, not a claim of a minimal read bank.

### Fault and physical-read scope

Only the **selected higher row bits** (one extra selected bit per odd-cap strict mark) are counted in the 14,537. The raw top parity tape is still supplied in full, along with address metadata and the initial exact gaps. A higher row bit is not automatically a physical raw-gap bit. This is precisely a sparse height-observation certificate. At fixed mark addresses, the observed bit vector can be protected by the [shortened Hamming weight-three bank](https://github.com/eliottcassidy2000/math/blob/62aa57eae1c0fff2c93e0c9768cab84df6f95c35/research/euler-gilbreath-strict-flag-simultaneous-query-incidence.md): 14,551 XOR queries and 43,611 bit incidences recover all 14,537 supplied marked bits against one wrong answer. Here the parity tape and cap are assumed correct; protection of raw parity under errors is a separate coordinate problem, as in the earlier driver tests. The minimum query count claimed by the Hamming bound is for recovery of the full arbitrary bit vector, not for recognizing only this structured finite certificate.

## Replay without building the giant triangle

Pack top parity of the actual million half-gaps into a binary integer whose bit i is top entry i. To advance row by K apply p <- p XOR (p>>b) for each binary power b contained in K; mask to the new row width. The strict marks at row0 are chosen directly from actual nonextreme top entries. At each later odd-cap stage the true tape is binary because its actual row146 is binary and the first scheduled K is >=146; choose a parity1 cell and certify it by high bit v2(C−1)=0. Use greedy rightmost hitting placement. For even caps scan for the longest zero run in p. For the suffix test, pack raw parity with one extra low-end shift by one so bit j represents the first driver at endpoint j. Advance R directly using left-shift XOR factors for the bits of R. Then advance one driver at a time by left shift XOR, accumulating the count at all valid endpoints j>r; bit-plane counters and threshold76 suffice. The highest unset certified-endpoint bit gives the exact last unresolved position. Repeat recursively.

The savings follow the interval shape: choosing K roughly n/D gives O(C D) marks per level and reset at roughly 38 n/D plus the even-step advances; thus geometric prefix shrinkage produces a small number of nested height certificates on this specific tape. This scaling is a conditional design principle for infinite prefixes, not an assertion that the needed marks and suffix counts always exist on actual primes.

## Proof frontier

The certificate achieves an exact separation of concerns: instead of supplying an already binary row, it supplies 14,537 higher-bit strict marks spread across the marked prefix geometry; the raw parity then pays the resulting height on the *same* prefix. These strict-bit observations still come from the actual arithmetic tape. The remaining prime-side problem is to produce them with recurrence and a cap uniformly across arbitrary prefixes (or find a different unconditional arithmetic certificate). The fact that one million gaps admit this sparse finite proof does not resolve Gilbreath.
