# Actual cap-seven odd runs have at most 66 gaps through 10^21

For the gap alphabet {2,6,10,14}, the [all-height admissible ceiling is 68](https://github.com/eliottcassidy2000/math/blob/35414d9291b568f4ca8dde12603a9a72eb558a69/research/gauss-gilbreath-full-cap-seven-odd-alphabet-ceiling-68.md). The [previous finite exclusion dropped the actual ceiling to 67](https://github.com/eliottcassidy2000/math/blob/6772f26ffb249b447ad7494dcb67dfe4c714a4e8/research/hadamard-gilbreath-cap-seven-68-excluded-through-ten-sextillion.md) through 10^22. This step excludes **67 as well through 10^21**, so every actual start at or below that cap has at most 66 such gaps. This does not assert a 66-gap witness.

Run the [six-phase extremal census](https://github.com/eliottcassidy2000/abstract-structures/blob/fbc9d68ba1f5a9386cc330a4b9fb86787f6f42c6/abstract-concepts/gilbreath-cap-seven-68-six-forced-start-phases.md) with required length 67 instead of 68. It gives 13,056 patterns before the primes 29 through 67, and **6,832** after. Every remaining word still leaves exactly one missing residue at each prime through 23. The words pin their starts to **18 phases**, each with at least 57 compulsory prime marks common to all words in that phase. Of the 6,832 words, only 4,480 are prefixes or suffixes of an admissible 68-gap word. So restricting to deletions from the extremal catalog would miss 2,352 cases.

The table applies the same [bounded CRT audit](https://github.com/eliottcassidy2000/math/blob/6772f26ffb249b447ad7494dcb67dfe4c714a4e8/research/hadamard-gilbreath-cap-seven-68-excluded-through-ten-sextillion.md) to these compulsory marks. No probabilistic primality tests are used. Every individual candidate from the CRT joins fails on a prime at most 223.

|Start mod 223092870|Words|Compulsory marks|Individual starts after CRT|Largest prime rejecting a leaf|
|---:|---:|---:|---:|---:|
|35612363|416|59|1179622|167|
|35612371|416|59|943618|167|
|35612377|832|58|1179622|167|
|50591603|145|61|189393|127|
|84228701|288|59|1640062|181|
|84228707|288|59|1490860|181|
|105103039|636|57|4218720|193|
|105103043|395|57|3004269|193|
|117989269|526|57|6516852|223|
|117989273|505|57|5883328|223|
|138863537|288|59|1491189|167|
|138863551|288|59|1640226|163|
|172500689|29|63|113340|113|
|172500697|58|62|162535|139|
|172500701|58|62|173501|113|
|187479907|416|59|704544|157|
|187479911|416|59|1179539|151|
|187479917|832|58|1179539|157|

The number of individual starts after CRT is 32,890,759 and none survive. Since a longer actual run automatically begins with a 67-gap block, the exclusion covers all longer lengths through the same height cap. The small-start check in the original 68-gap census already rules out a long run starting at or below 23.

Replay: use the linked six-phase generator with `lift(P.slice(0,7),P.slice(7),67)`. Group by the same normalized CRT residue a, retaining the offset arrays `w.map(x=>x-w[0])` for each group in the object B. Then run the prior bounded CRT audit with `audit(B,10n**21n)`; verify 18 groups, the counts in the table, and no survivors.
