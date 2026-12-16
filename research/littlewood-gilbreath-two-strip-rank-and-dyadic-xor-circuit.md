# Exact two-strip parity rank and dyadic XOR circuits in Gilbreath

**Scope.** The rank and dependence statements are exact for the parity of every integer tape, with probabilities only for independent fair input bits. The actual-prime replay below is finite and does not settle a uniform parity-run estimate, an odd-prime run estimate, a prime-gap bound, or Gilbreath. This extends the one-column binomial identification in [the vertical run restart](fermat_gilbreath_marked_k4_even_block_restart_20261213.md) to two *displaced* run tests; the [last-black terminal collar](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-first-failure-terminal-collar.md) explains why correctly aligning these reads matters for actual ancestry. [Odlyzko's original verification](https://www-users.cse.umn.edu/~odlyzko/doc/complete.html) is computational background. The recent [Collatz boundary register](littlewood-collatz-marked-height-boundary-and-smoothing-obstruction.md) motivates comparing a named first crossing, not just the sizes of two unmarked windows.

## Two strip formula

For parity bits u at the top of the half-gap triangle, represent the output at column i and depth d by the linear-form polynomial x^i(1+x)^d over F₂. This is exact since |a−b| and a+b have the same parity. A strip at depth d, columns a through a+L−1, spans (1+x)^d times the polynomials supported in [a,a+L−1].

Take a second strip at depth e≥d, columns b through b+M−1. Let k=e−d. Its intersection with the first strip space has dimension
```
q = length( [b,b+M−1] ∩ [a,a+L−1−k] ).
```
An empty or reversed interval has length zero. To prove it, cancel (1+x)^d. Multiplying a nonzero polynomial by (1+x)^k preserves its least occupied index and increases its greatest occupied index by k. Thus the first strip accepts exactly the coefficient vectors of the second lying in that eroded interval. The relation basis consists of the q named deep outputs in this interval expressed by the Pascal stencil wholly inside the shallower strip. Rank is L+M−q. Accordingly an assigned pair of output words has probability zero if it fails one of those q equations, and otherwise exactly 2^(-(L+M−q)), under fair input. There are no other compatibility equations.

For *constant parity of unspecified color*, a length-L strip is constant iff its L−1 children one row later are zero. Use the same formula with lengths L−1 and M−1. For equal widths L, equal start, and depth separation k≥0, the two run indicators have joint probability 2^(-(L−1+min(k,L−1))). Once k≥L−1 the indicators are independent although their ancestry can overlap. For k=1, conditional on the shallower length-L run, the deeper same-start length-L run has probability 1/2, not 2^(-(L−1)). This is true even if the input tape consists only of independent fair bits. With no probability assumptions, on the shallower run the deeper run is exactly one extra bit test (the next parent has to equal the common parity). A shift of the start changes q and cannot be ignored.

## A three-strip conflict that all pairs miss

Take P a power of 2 and L≤P. Let A and B be disjoint width-L strips at row d starting at a and a+P. Let C be the width-L strip at row d+P starting at a. Frobenius gives C=A XOR B entrywise. Each pair of full strip words is independent under the fair-bit model, but the full triple has rank 2L, not 3L. In particular the three pairs of prescribed whole-strip words (zero,zero,ones) are individually allowed while the triple is impossible. More generally all congruently placed width-L strips using spatial/time translates of P split into L independent copies of the coarser parity triangle under fair input: after row d, each column class modulo P has its own inputs, and each P-step update uses only that class. Independence of row-d bits itself follows from the triangular leading monomials. This is the dyadic version of retaining named gluing constraints instead of just checking all pairs.

The two-strip calculation also holds for ordinary signed linear differences over any finite field, replacing 1+x by 1−x and 2 by the field size. It does not automatically apply to odd-prime absolute differences: on any fixed nonzero-sign chamber it applies to the zero tests only if multiplying by cell signs gauges that chamber to the ordinary signed linear recurrence. A discrepancy between the two products of edge signs around a diamond prevents such a gauge. Even when the gauge exists, conditioning on a real chamber does not leave the field inputs automatically uniform. Neither step is an issue for parity.

## Actual consecutive odd-prime half-gaps through 2,000,000

Use starts where all tested rows through depth 63 exist. The numbers are counts of length-L constant (either color) windows. Row-depth labels refer to the normalized half-gap triangle, not the triangular array beginning with all primes.

| L | starts | depth 31 | 32 | 63 | both 31 and 32 | both 31 and 63 |
|--:|--:|--:|--:|--:|--:|--:|
|4|148865|19547|18706|19748|9968|2670|
|8|148861|1270|1154|1305|656|12|
|12|148857|96|70|98|44|0|
|16|148853|1|3|15|0|0|

At L=8 the fair control predicts about 581.49 joint occurrences at depths 31/32 and 9.09 at 31/63. Treating two rows as independent would predict 9.09 in both cases. Thus most of the large close-depth contrast is an exact overlap phenomenon, not evidence for prime-specific dependence. Overlapping starts prevent interpreting these counts as independent Bernoulli samples. These are finite counts with one choice of depths, not uniform estimates.

Replay: sieve primes up to and including the cutoff, discard 2, reduce their consecutive half-gaps mod 2, and iterate the adjacent XOR. At a given length L check starts 0 through len(row63)−L inclusive; count the windows with all entries equal. Separately the two-strip rank formula was checked by binary elimination for 141,120 banks: 0≤d≤4, 0≤e−d≤8, 0≤a,b≤6, 1≤L,M≤8. Generate the rows by recursively XORing f with its one-step shift and shifting by the listed starting indices. No sample input signs are needed for that algebraic replay.
