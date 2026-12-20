# Actual cap-seven odd runs have at most 65 gaps through 10^20

For consecutive-prime gaps in {2,6,10,14}, no run of 66 can begin at or below 10^20. This lowers the [67-gap exclusion through 10^21](https://github.com/eliottcassidy2000/math/blob/37bfb588a5d8ccd501915f1bab5eeceb24370cd1/research/hadamard-gilbreath-cap-seven-67-excluded-through-10e21.md) by one step at a lower height. It does not claim a 65-gap example or an all-height exclusion.

The admissible census now has **23,272 words and 34 start phases** modulo 223,092,870. The crucial difference from 67 and 68 is that the phase need not be unique for a word: 320 words leave **two holes mod 19**, and both branches must be kept. All other primes through 23 leave a unique hole. The equivalent start-phase incidence total is therefore 23,592. In each phase 53 to 62 prime marks are compulsory. Exact CRT and divisibility checks using only those marks rule out all 14,937,496 individual representatives after the CRT joins; the largest rejection prime needed was 269.

| Start phase | Word incidences | Compulsory marks | Individual starts after CRT | Largest prime rejecting a leaf |
|---:|---:|---:|---:|---:|
|11353957|1056|54|752953|223|
|11353961|1056|54|1025171|179|
|35612363|2432|54|956097|167|
|35612371|2432|54|1115147|167|
|35612377|416|58|117917|137|
|35612383|512|58|251640|139|
|35612387|512|58|126530|137|
|50591603|58|61|18823|103|
|50591617|145|60|23821|103|
|50591621|145|60|33639|107|
|84228701|1168|53|958354|167|
|84228707|288|58|172712|137|
|84228709|192|59|149358|139|
|84228713|192|59|212036|137|
|105103039|318|57|421755|151|
|105103043|208|57|300474|151|
|105103049|666|56|705972|151|
|117989269|348|57|651817|179|
|117989273|318|57|588417|151|
|117989279|526|56|706109|179|
|138863537|1216|53|878416|181|
|138863551|288|58|172878|127|
|138863561|336|58|264985|137|
|172500689|58|61|21310|103|
|172500697|116|60|29301|127|
|172500701|116|60|31070|103|
|172500703|29|62|14993|103|
|172500707|29|62|18945|107|
|187479907|2528|54|923951|163|
|187479911|2528|54|1308065|163|
|187479917|416|58|117894|151|
|187479931|832|57|209108|151|
|211738313|1056|54|797215|269|
|211738321|1056|54|860623|269|

## Reproduction

Use the [nested base-wheel generator](https://github.com/eliottcassidy2000/abstract-structures/blob/fbc9d68ba1f5a9386cc330a4b9fb86787f6f42c6/abstract-concepts/gilbreath-cap-seven-68-six-forced-start-phases.md), with requested length 66. It returns 32,064 distinct words before applying primes 29 through 67. Normalize each admissible word to offsets from its first mark. For each prime through 23 compute every missing residue and extend all existing CRT branches by each possible negative missing residue. Store the word in each resulting normalized start phase, not just the first. Then call the [exact bounded CRT audit](https://github.com/eliottcassidy2000/math/blob/6772f26ffb249b447ad7494dcb67dfe4c714a4e8/research/hadamard-gilbreath-cap-seven-68-excluded-through-ten-sextillion.md) on the resulting object and bound `10n**20n`.

The base enumeration is complete because no walk crosses a gap beyond 14 in the base-wheel components; the possible 19- and 23-phase exclusions are all tried. No prime above 67 can be covered by these 67 marks. The compulsory-list test is necessary even when a word is counted in two phases. Every run of at least 66 yields a length-66 prefix, so elimination of the prefix rules out longer runs as well. As in the original wheel proof, small starts at or below 23 have already been checked separately.
