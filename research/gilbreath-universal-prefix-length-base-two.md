# The exponential rate of universal Gilbreath prefixes is exactly base two

Let P(n) be the least worst-case number of physical gaps in a single common prefix that realizes every downward-closed family containing the empty set on n labeled alternative width-eight third-or-later continuations. The family may choose its prefix and branch marks. No compulsory parallel background branches are allowed. One may require the original unscaled 16-gap stem, a common alternating filler and the strict depth-eight first-hit convention, as in the [forward/reverse construction](https://github.com/eliottcassidy2000/math/blob/c78a4b56a1b1799ca666a905d05133e29e37ab09/research/gilbreath-admissibility-complex-universal-without-background-branches.md).

Write M_n=binom(n,floor(n/2)). Then
```
Ω(M_n/n) ≤ P(n) ≤ O(n M_n),
P(n) = 2^(n+O(log n)).
```
In particular the nth root tends to 2. The lower bound allows either optional mask and arbitrary prefix gap values; the upper uses only full optional blocks and starts with the actual unscaled stem. It is a count of physical gaps, not of their sizes or bit-length.

## A wheel can read only holes that some optional branch reaches

Put T=P+1+8n. Primes exceeding T cannot fill even the union of all the branches. At a prime p≤T work in coordinates centered at the common seam, independently of its integer value. For fixed masks, the n marks and one common filler modulo p determine the next eight offsets in each of the n continuations. Their union U has at most 8n points.

If the stem leaves a hole *outside* U, no optional subset fills this wheel. Encode this whole outcome by one inactive symbol. Otherwise the only unknown is the stem's hole subset of U, for which at most 2^(8n) masks are possible; a branch selection fails on this wheel exactly when its union covers that subset. Thus, for length at most P, the number of distinguishable admissibility families is at most
```
2^n · prod_(p≤T) [1 + p^(n+1) 2^(8n)].
```
The initial 2^n allows both optional masks. The product counts potentially unrealizable parameters too, which is safe for an upper bound. The logarithm is O(nT) by [Chebyshev's bound](https://www.math.tau.ac.il/~rudnick/courses/analytic%20number%20theory%202022/elementary_primes_in_AP.pdf#page=5) on the log primorial and the trivial bound on the number of primes up to T. There are at least 2^M_n different families for n≥2: choose any subset of the middle layer to be the minimal forbidden sets. So n(P+1+8n) must be at least a constant times M_n, proving the lower bound. This is why counting all stem residues independently costs an unnecessary factor proportional to the prefix length.

## The existing prefix construction reaches the same exponential rate

Let m be the number of minimal forbidden sets of the input. Their antichain has size at most M_n: each set of size k is in k!(n−k)! maximal chains and the chain collections of an antichain are disjoint. Choose the first m primes exceeding 17+8n. The largest is O((m+n) log(m+n+2)) by the prime-count estimate. At each designated prime, an inclusion-minimal full-mark cover of the original holes has at most p members, since each member needs its own private hole. Reserve the members for the forbidden set's labels and absorb the rest into positive forward/reverse loops modulo that prime, as in the linked construction. The very same loop slots can be reused at every prime by CRT. There are at most the largest designated prime many loops, each costing sixteen physical gaps. If m=0 use no loops and silence every optional branch at all relevant primes. The exact first hits, neutralization at undesignated primes, and preservation of the unscaled stem are as in that construction. This yields O((m+n) log(m+n+2)) physical gaps and hence O(n M_n) uniformly. Stirling's estimate gives the claimed exponential rate.

## Archive draws and scope

The [joint-legality atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/joint-switch-legality) and the [ten-pair cutoff](https://github.com/eliottcassidy2000/math/blob/95bcf99acfa38a6896192ac139ff7eeb956df3c5/research/gilbreath-no-background-exact-ten-disjoint-forbidden-pairs.md) motivate counting whole-subfamily observables, not just the conflict graph. Three older draws:
* [Two-sheet prefix receipt](https://github.com/eliottcassidy2000/math/commit/9eb19b215d607cc822e81e0e4e27bcce0e102718) treats history as an interface rather than its entire record. Here the interface is one inactive symbol or the exposed holes.
* [Tournament Walsh band-limit check](https://github.com/eliottcassidy2000/math/commit/46e39c51a8597a9542d018dd791e64f994d91708) suggests counting the labels an observable can see before counting configurations. No exact spectral restriction is transferred to the wheel.
* [Flip-hierarchy archive](https://github.com/eliottcassidy2000/math/commit/88a3c7a0da32b37ccabd45f162b8fa3bbdddef4f) separates pair effects from full interaction layers. Here the freely chosen middle layer is what supplies the counting obstruction.

The polynomial factor and the optimal cost for individual complexes remain open. Neither the encoding nor the constructions assert an occurrence among actual consecutive primes.

**Later refinement.** The [unlabeled-incidence bound](https://github.com/eliottcassidy2000/math/blob/55b110bd20576c2211b6729e455c5b2925d97c28/research/gilbreath-universal-prefix-lower-bound-unlabeled-incidence.md) and [independent slot-entropy proof](https://github.com/eliottcassidy2000/abstract-structures/blob/8148e0aafdce6bedb1c66e6e7d943336cf19f201/concepts/guarded-computation/gilbreath-universal-prefix-slot-entropy-and-moment-code.md) strengthen the lower bound to Ω(M_n/log n) by retaining equality types of optional slots rather than labeling their residues. This improves the polynomial factor; the exact base-two rate above is unchanged.
