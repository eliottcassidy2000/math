# Every depth-38 wheel in the two-hot Gilbreath model

[Standalone JS replay](https://github.com/eliottcassidy2000/math/blob/3e9eac3d92f915615c235face72878993a36954f/04-computation/gilbreath_two_hot_wheel_clutter_20261214.js). This finishes the prime-swap question left by [Kaczynski’s depth-38 table](https://github.com/eliottcassidy2000/math/commit/5e701b0065ba15aa941be643e3864193dca92290) and [Euler’s smaller sufficient wheel](https://github.com/eliottcassidy2000/abstract-structures/commit/588c350ec8fb23a2f61542841e0f653653b19f21).

Use a word of 39 normalized gaps g=(prime gap)/2−1. A hot gap is a digit at least 4. Assume at most two hot digits, and bound every digit by H. Say a prime *vetoes* the word when the partial sums of g+1, including 0, exhaust that prime's residues. For odd primes this agrees with the physical offsets 2(g+1).

**Exact classification.** Every sufficient set of prime tests contains B={3,5,7,23}. Relative to B, the inclusion-minimal additions are:

| H | Minimal additions to B |
|---:|---|
| 8 | {11,13}, {11,17}, {13,17} |
| 9 | {11,13}, {11,17}, {13,17,19} |

Sufficient means that every word of this cap and quota not vetoed by a tested prime has a binary absolute-difference apex at depth 38. Adding further prime tests cannot hurt. In particular the four common primes are individually indispensable; 11 and 13 are individually dispensable. At cap nine, 19 becomes necessary only on the branch that chooses to omit 11.

## The four singleton and four residual witnesses

Each literal word has 39 digits, at most two hot digits, and apex at least 2. The indicated sets are its **full** veto sets, not just its failures among a selected wheel. No prime above 37 can exhaust 40 positions (the next prime is 41), and the physical offsets are all even.

| Exact veto set | Word |
|---|---|
| {3} | `000301103213114400030330303313022203033` |
| {5} | `202122013132131202212223131013104021802` |
| {7} | `012021012322212021201322212021024322812` |
| {23} | `010132122322212021087012310123222123101` |
| {11,13} | `321021232101321312322120210750123212232` |
| {11,17} | `212322132120123210132107801321012321021` |
| {13,17} | `313210123213123210132122232101202108402` |
| {11,19} (cap nine only) | `321232120123210132197013212223221232101` |

## Sufficiency, and why counting classes instead of tests matters

Let E(w) be the full veto set of a height-at-least-two word. Every valid wheel hits every E(w). Therefore the complete proof object is the family of inclusion-minimal E(w); multiplicity and additional prime vetoes on the same word do not change the decision. This is a hypergraph transversal calculation, not independent attribution of evidence to one prime per word.

Partition the enumeration into canonical bad-parent cones. A word is bad if its apex is at least two. Any bad word has a bad one-end deletion: two binary parents have a binary difference. Prime admissibility and the hot quota pass to each deletion. Enumerate all eligible width-five seeds, then give a word to its left parent if that parent is bad and to its right parent otherwise. An appended site updates the exposed difference diagonal in one fold; for a prepend, the penultimate fold entry identifies the competing left parent. Residue occupancy sets are shifted on prepends and extended by one point on appends. The replay uses only the four mandatory modular vetoes internally, and reads all remaining prime tests at the depth-38 leaves. Reversal is counted separately.

At cap nine there are 2,987,427 visits including shallow seeds, and 5,810 bad depth-38 words after B. The cap-eight restriction leaves 5,092. Removing supersets from their exact veto sets gives three residual pairs at cap eight: {11,13}, {11,17}, {13,17}. At cap nine, {11,19} is the sole added minimal veto set. The witnesses above certify necessity even against arbitrary prime substitutions. Hitting the triangle demands two vertices; hitting the new pair adds 19 only if the choice omits 11.

## Splicing without a global quota

In an arbitrarily long actual prime interval past the largest tested prime, with normalized cap H in {8,9}, put a mark on each 39-gap window that contains at least three hot digits. Every nonbinary depth-38 cell must lie on a marked window. Hence any deeper nonbinary cell needs a marked starting window in its backwards dependency interval. In particular, **unboundedly many hot gaps** are allowed in the whole input strip if every three successive hot positions have first-to-third separation at least 39: the full depth-38 row then becomes binary, permanently. The same locality argument applies to increasing integer sites satisfying all named prime tests. There is no assertion that genuine primes obey this cap or separation globally, nor that these witnesses occur as consecutive primes. This does not prove Gilbreath’s conjecture.

## A mixed-cap strip theorem from Hadamard’s five-hot certificate

Use the common wheel {3,5,7,11,13,17,19,23}. [Hadamard](https://github.com/eliottcassidy2000/math/commit/451bb170b6f4224664d5c9f354652625b47deaf1) handles normalized cap 6 and quota five at depth 38. The cap-nine result here handles quota two at the same depth. Thus **the whole strip cools by depth 38** if, for each 39-gap window, either (A) its cap is 6 and it has at most five hot gaps, or (B) its cap is 9 and it has at most two hot gaps. The branch can vary from site to site. No alignment or matching at the seam is needed because both certificates prove the actual cell at the same depth, then the binary row is absorbing. This strictly enlarges both uniform local hypotheses: for example, a cluster of five digits 4 and a separate digit 9 can coexist with at least 39 slots from the cluster to the digit 9 (as a mark pattern, not an assertion of prime realizability).

For a one-level-earlier version, the [cap-seven, two-hot depth-34 certificate](https://github.com/eliottcassidy2000/math/commit/5e701b0065ba15aa941be643e3864193dca92290) lets a 38-gap window of cap 7 and at most two hot digits pass at depth 37. Hadamard’s depth-37 hull test also lets a cap-six window pass if it has at most four hot digits, or exactly five covering fewer than 19 consecutive slots, using the named full-admissibility checks for that census. Combining those local alternatives with all the corresponding prime tests gives a depth-37 binary strip. Neither mixed rule supplies these local mark conditions for all actual prime gaps.
