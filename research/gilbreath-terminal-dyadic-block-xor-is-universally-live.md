# The specified terminal shifted block-XOR sees the prime clock

The [block phase-rank repair](https://github.com/eliottcassidy2000/math/commit/ef8f1554b7759f2f7cc3a1421ed7a9d80e0af758) proves some dyadic time alignment has a nonperiodic block-XOR output. In contrast to [sampling one time per block](https://github.com/eliottcassidy2000/math/commit/c2f812dc780a14b90ae67a87937cd343255e49d7), here every output sums P whole time steps. The terminal alignment h=P−1 always works and is the only nonzero linear combination of block alignments guaranteed by the long color runs alone.

Use the phase-rank notation: P is a power of two, i is the fixed column, c is the input prime color, and the block output for alignment h is the binary binomial transform of
```
 A_h(k) = XOR_(r submask h) a_r(k)
 a_r(k) = c_(i+Pk+P−1+r) XOR c_(i+Pk+P+r).
```
At h=P−1 all r are submasks. The sum is the change between c_(i+Pk+P−1) and c_(i+P(k+1)+P−1). By [Shiu](https://doi.org/10.1112/S0024610799007863), the sampled color tape at that stride has arbitrarily long runs of both colors. Its change tape has arbitrarily long zero runs and infinitely many ones, hence is not eventually periodic. The binomial transform preserves eventual periodicity in both directions. Thus blocks starting at time Pj+P−1 are a specified live alignment at every dyadic scale. This is only a parity statement about the integer wall.

For optimality under just the long-run assumption, any other XOR of alignments corresponds by invertible Pascal mixing to a proper subset R of spatial seam phases. Choose r outside R and concentrate all changes of a synthetic tape in that phase: use monochromatic blocks of length P, aligned so all their boundaries are in phase r, and assign the blocks successive constant-color runs of unbounded lengths of each color. Only a_r can be nonzero, so the chosen output combination vanishes identically. No claim is made that actual primes realize the synthetic tapes.
