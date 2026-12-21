# Exact cap-three exponent for every fully supported finite-memory gate source

[Euclid's sharp order-one rate](https://github.com/eliottcassidy2000/math/blob/0cf143066351e991362d470b1dc85f7eb815507e/research/euclid-gilbreath-markov-binary-lane-sharp-exponent.md) and [Hardy's memory-two counterexample to using just three cycles](https://github.com/eliottcassidy2000/math/blob/d3d68a35af1566ce2f42eb857d0e440905896986/research/hardy-gilbreath-boundary-spike-newton-charge.md) extend to an exact rate for cap three at arbitrary finite memory. The relevant cycle bank is the zero word and the Pascal masks, not all cycles of the Markov graph.

Let the stationary binary source have memory m and both transition probabilities strictly positive at each of its 2^m histories. For a periodic binary word w, let a(w) denote its mean log transition weight, using cyclic histories. Include w=0 and the periodic words
`w_j(i)=binom(i,j) mod 2`, j≥0, with their standard least dyadic periods. Define A as the supremum of a(w) over this bank. Then the supremal height-three survival probability after T double steps has T-th-root limit **exp(A)**. The formula allows arbitrary height backgrounds, including backgrounds depending on the initial gates. The lower bound needs only deterministic binary backgrounds.

## Lower bound: one impulse survives

The left Pascal column of w_j is exactly the unit impulse at j, since Δw_j=w_(j−1). The [sharp boundary cap](https://github.com/eliottcassidy2000/math/blob/41b5676fe93573ec3da659d5763350f5f487e09d/research/erdos-gilbreath-periodic-gate-sharp-boundary-cap.md) is therefore three (two for w=0). A realization of the source matching the named period prefix has log probability T a(w)+O_w(1). Taking the supremum gives the lower limit.

## Upper bound: arbitrary high impulse orders do not hide new exponents

At cap three, a surviving path has at most one charged gate. By [Euclid's enumeration](https://github.com/eliottcassidy2000/math/blob/ad41b15c2feb3e0c67ba2bc0dfffab3c0e4958b4/research/euclid-gilbreath-one-gate-path-polynomial-small-ball.md), there are only O(T²) feasible gate words, and each is zero or a consecutive range of a translate of w_j. This is a necessary condition even with adaptive heights.

Fix a dyadic block size B≥m, and align blocks in the **untranslated** index i of w_j. Write j=BJ+j_0 and i=BI+i_0. Lucas's rule gives
`w_j(BI+i_0)=w_J(I) w_(j_0)(i_0)`.
Thus every complete B-block of any translated mask is either zero or exactly B entries of the repeated lower mask w_(j_0), with its period dividing B. This remains true for negative i after periodic extension. Every complete block has cyclic log weight at most BA. The actual preceding history replaces at most the first m transitions relative to that cyclic calculation. Put L=max|log P(bit | history)|, which is finite by full support. The replacement costs at most mL per block. The at most two partial blocks and the initial distribution change the bound by O(BL+1). Uniformly over all j and translations, the total log probability is consequently bounded above by
`T(A+mL/B)+O(BL+1)`.
The polynomial word count does not affect the exponential rate. Let T grow for fixed B, then let B grow dyadically. This proves the equality of the upper and lower limits. Full support is used here: one forbidden boundary transition could invalidate a cyclic block comparison.

## The best cycle can be found in a finite bank

For j≥1 with least period P=2B, write j=B+j_0. The period is the concatenation of a B-zero block and a B-block of w_(j_0). The same two interfaces show
`a(w_j)≤(a(0)+a(w_(j_0)))/2+2mL/P`.
If any known cycle beats the zero tape by d>0, every period P>4mL/d lies strictly below A. Hence A is a maximum in a finite bank, with that explicit cutoff. If none beats zero then the zero tape attains the maximum by definition. Independently, computing all masks of period at most B approximates A from below with error at most mL/B, by the same uniform block argument. There is no assertion that the winning cycle is a prime-gap pattern.
