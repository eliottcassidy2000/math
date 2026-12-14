# The seven individually essential primes for the cap-four depth-46 certificate

**Exact wheel theorem.** Suppose \(S\) is any set of primes, possibly infinite. For every 47-letter word in \(\{0,1,2,3,4\}\) whose physical offset set passes every prime test in \(S\), the depth-46 absolute-difference apex is binary **if and only if** \(S\) contains all of \(3,5,7,11,13,17,19\). The physical offsets are zero and the successive partial sums of \(2(g+1)\); passing prime \(p\) means not covering all residue classes modulo \(p\). In particular the seven-prime set is the unique inclusion-minimal certificate among all prime-residue tests, not merely among initial segments.

Sufficiency is the [two-diagonal depth-46 exhaustive certificate](https://github.com/eliottcassidy2000/math/commit/c9b8cf13157e2bbf99fb05b49821b1f6cc841da8), via its hereditary bad-parent recursion. Necessity follows from the seven witnesses below. The witnesses for 11, 13, 17 and 19 are [Euler's](https://github.com/eliottcassidy2000/abstract-structures/commit/45d1508ba76301ba3dcca964f0f8e86374ca6fd7); the first three close the remaining cases.

| Sole exhausted prime | Normalized word |
|---:|:---|
|3|`02024220244044440444044444244024400424242440222`|
|5|`42040420222242040404024042204022240420422022222`|
|7|`43404043404343210404010404043401043401204313242`|
|11|`04010402212340423212343432104043404340404321042`|
|13|`24012340404340404340123434321232422321220401040`|
|17|`21234343104343434040401040404321012343431043212`|
|19|`24040401234043434321232122232243404040432122232`|

Each witness has 47 entries and exact integer apex 2. To check all omissions, the following lists the distinct-residue counts in the order (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47). No prime above 47 can be exhausted since there are only 48 offsets.

```
3: 1 3 4 6 10 12 16 18 22 25 24 29 34 31 27
5: 1 2 5 6 10 12 16 18 21 28 29 32 34 31 33
7: 1 2 4 7 10 12 16 18 22 27 28 31 35 37 36
11: 1 2 4 6 11 12 16 18 21 28 30 30 31 36 33
13: 1 2 4 6 10 13 16 18 22 28 28 31 31 36 32
17: 1 2 4 6 10 12 17 18 22 26 28 33 34 36 37
19: 1 2 4 6 10 12 16 19 22 28 29 30 32 34 33
```

## A canonical cut eliminates duplicate growth

The earlier two-boundary search kept the full breadth layer to deduplicate words. Instead, give each bad word its bad left parent (drop the final letter) if that parent is bad, and its right parent otherwise. At least one is bad since |a-b| is binary when both parents are binary. Use full admissibility except for the nominated omission; each subword inherits the residue condition by translation and deletion.

When appending to a bad word, the chosen parent is automatically the old word. When prepending, the new left antidiagonal's penultimate cell is the left-parent apex; prepend only if that cell is binary. Thus canonical ownership is available during exactly the same fold that computes the child's apex. Seed all legal bad five-letter words once. Depth-first enumeration now needs just the registers on the current stack, not a breadth-layer visited set. This applies to any alphabet, hereditary word filter and stable set of heights for the binary operation. Formal mechanism parallels the marked seam in [slot transport](https://github.com/eliottcassidy2000/math/commit/798d2bd0fcb181c30eadd281f4e90c7c829461b8), two-sided pruning in the [odd Rule 30 clock](https://github.com/eliottcassidy2000/math/commit/30a834b4668b8bba35a36c5b69787cf8821f024f), and the duplicate-root accounting in [folded excursions](https://github.com/eliottcassidy2000/math/commit/7a77b762761f838ce3b1fa384a7fbbe6a3a0f9d3). The theorem itself needs only the literal certificates for necessity; no traversal heuristics enter that proof.

This settles the exact cap-four wheel problem, not an all-order prime cap nor Gilbreath's conjecture. The witness for each omitted prime actually fails that prime's test, so none is claimed to occur among consecutive large primes.
