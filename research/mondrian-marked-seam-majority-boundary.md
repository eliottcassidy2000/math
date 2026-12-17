# The marked seam majority boundary: one report versus any report

The [exact witness-count compiler](https://github.com/eliottcassidy2000/math/blob/c34dfc0f69609130059e7a8ff6d94995200f4937/research/mondrian-seam-fiber-multiplicity-paired-collision-law.md) turns a Boolean circuit C(x,y) into a weighted marked fixed-grid seam network with precisely one equilibrium per accepted full input. Report just the low ports for x. The profile f(x) counts the accepted y, not merely whether one exists.

To make a scale-independent majority question, include a **reference seam** g with the same visible coordinates. Ask whether f(x)>g(x) anywhere. This is **NP^PP-complete**, even when the reference count is constant across all x and both profiles have full support. With a single nominated report the question is **PP-complete**. Thus independently optimizing which projection to read is itself a complexity jump.

For membership, guess the visible report, then use a PP comparison of two #P counts. Explicitly equalize their witness lengths by zero padding, then use a first fair bit to test the first predicate on one branch and the *negation* of the second predicate on the other. A strict majority holds precisely when the first count exceeds the second. This construction also works for the nominated report without guessing it.

For hardness use [E-MAJSAT](https://arxiv.org/abs/cs/9808101), the NP^PP-complete problem asking whether some x allows a strict majority of y (take m=|y|>=1). Feed the exact seam compiler two circuits with m+2 hidden bits. A two-bit branch index determines their output. On 00, the first circuit evaluates C and the reference evaluates one designated bit of y. On 01 they both accept all y, and on 10 and 11 they both reject all y. The resulting seam counts are
```
f(x) = 2^m + # { y : C(x,y)=1 },
g(x) = 2^m + 2^(m-1).
```
Every x occurs on both sides; the same proof with x absent or forced proves PP-hardness for a nominated report. All the lower bounds are in the same fixed-height-interval, polynomial-weight marked model; no exponentially large weights are involved. For the dual all-reports weak inequality f≤g the class is coNP^PP.

Why the earlier collision trick does not give this classification on its own: the square of the difference is nonnegative and detects either sign; a strict majority cares **which** side is heavier. E.g. the complete profiles (2,3) and (2,2) give the same squared collision gap after swapping the two views, while existence of a strict excess changes. The reference above isolates a common threshold without erasing the signed incidence. These are not statements about unmarked square tilings or P=NP.
