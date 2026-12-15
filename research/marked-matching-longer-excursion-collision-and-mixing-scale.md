# Mixed matching excursions: a square-root collision scale, but no early partner mixing

The [two-mixed-state exact law](https://github.com/eliottcassidy2000/abstract-structures/blob/28437d6960e8281bd51dfa6659dc28ccf32fdecd/marked-matching-walk/two-mixed-states-all-size-return.md) extends to growing durations in two ways. For m tags per shore and an excursion with exactly ℓ mixed states, let L=ℓ−1. Parity is fair at return by the [same-shore sign involution](https://github.com/eliottcassidy2000/abstract-structures/blob/14e2610090ef6ce9d5b085b5f79b461fdf3de166/marked-matching-walk/clean-parity-exact-hidden-mode.md). But:

* If ℓ=o(sqrt(m)), the relative return law is within O(ℓ²/m) of an equal mixture of uniform products of L or L+1 disjoint transpositions. In particular even a growing excursion can remember almost all partners.
* If ℓ/sqrt(m)→c, the probability that the physical internal switches use only fresh disjoint pairs of original labels tends to exp(−2c²). This is an exact threshold for those histories, not the claim that all other histories mix.
* For every duration, the TV distance to uniform on S_m is at least `1−4^m/m^(m−ℓ−1)`. In particular it tends to one for every ℓ≤(1−ε)m, despite fair parity. The inequality is useful only when its right side is positive.

## Conditional histories and the collision law

Use the [marked-pair count](https://github.com/eliottcassidy2000/math/blob/761dcd18071dcf0cdeb1c4809dc62b4a56c10f93/research/fus-two-shore-matching-nine-clock-joint-law.md). From rung k (k internal pairs in each shore), the numbers of upward, downward and staying switches are
```
b(k)=binom(m−2k,2), d(k)=2k², s(k)=m(m−1)−b(k)−d(k).
```
The first mixed rung is 1, and the last must also be 1. Let Q be the tridiagonal matrix of these weights restricted to positive rungs. Each fixed-duration history has the same weight before conditioning, since the full switch graph is regular. The numbers of initial and terminal choices, binom(m,2) and 2, are independent of the intermediate count and cancel. Therefore the probability that all L middle switches stay at rung 1 and transpose two previously untouched original pairs is exactly
```
  product_{j=0}^{L−1} binom(m−2−2j,2) / (Q^L)_(1,1).
```
There are two initial labels sitting in the two internal pairs, and each fresh transposition uses two more distinct labels. The ending re-pairing of the two internal pairs is fair between restoring the initial two labels and transposing them. Thus on the counted histories the output is exactly the equal mixture of the two indicated permutation classes, by simultaneous relabeling (conjugation) symmetry.

The denominator is s(1)^L(1+O(L²/m²)) for L=o(m). Here is a uniform path bound at positive rungs. A path not staying at 1 has h rises and h falls, h≥1, and visits only rungs at most h+1. There are at most L^(2h)/(h!)² ways to place the upward and downward steps. After dividing each transition count by s(1), the upwards cost at most an absolute constant, the downwards cost at most C(h+1)^2/m², and the product of normalized staying weights is at most exp(C h L/m), using s(k)−s(1)≤2m(k−1). Since (h+1)^h/h!≤(2e)^h, the sum for h≥1 is bounded by a geometric series with ratio C' exp(C L/m)L²/m². This gives the stated denominator estimate.

Now s(1)=binom(m−2,2)+4(m−2). Taking logs of the numerator divided by s(1)^L gives, for L=O(sqrt(m)),
```
  −(2L²+6L)/m + O((L+1)^3/m²).
```
Indeed each factor is 1−(8+4j)/m+O((j+1)^2/m²). This proves the collision threshold, and for L=o(sqrt(m)) the complement has probability O(ℓ²/m), proving the claimed mixture bound. This keeps the actual sequence of switches, rather than classifying a recovered permutation as clean only by its parity.

## A macroscopic support test

Overlay each intermediate perfect matching with the initial one, counting a doubled initial edge as its own alternating cycle. One switch changes the number of alternating components by at most one, by splitting or merging the cycles through its two edges. Initially there are m cycles. On returning to the clean shore, the alternating cycle count equals the usual permutation cycle count. So any terminal permutation on an ℓ-mixed-state excursion has at least m−ℓ−1 cycles.

For a uniform permutation with C cycles, `E[m^C]=m(m+1)···(2m−1)/m! = binom(2m−1,m)≤4^m`: the cycle enumerator follows by inserting the new label either as its own cycle or at one of the existing cyclic positions. Markov gives uniform probability at most 4^m/m^(m−ℓ−1) on the support. This proves the TV claim and supplies a test that needs no individual partner labels once the permutation cycle structure is known.

Archive transfers: [actual-prime Pascal selectors](https://github.com/eliottcassidy2000/math/commit/a33c4dfe147bfd8f477e9edca162ec186ce792cc) separate a rigorous narrow-width certificate from global behavior; [2-primary square-boundary ranks](https://github.com/eliottcassidy2000/math/commit/eed82aa3b9584fe127c0dbf934ec52fd78073943) keep rank changes at a new depth distinct from the binary shadow; [the Fermat inversion quotient](https://github.com/eliottcassidy2000/math/commit/682bdb00cd2b6d396cae7f74a7ccd1630ba9bcbf) is another exact symmetry erasure that leaves a measurable quotient. This is a finite matching-walk result, not a claim that prime gaps obey this walk.
