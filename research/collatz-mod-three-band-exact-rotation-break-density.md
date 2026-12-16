# The narrow-band break density is an induced rotation statistic

Use the [persistent sixfold peak theorem](https://github.com/eliottcassidy2000/math/blob/f1378a224e3ea8cd5ffce925db4d42a21f86b1da/research/collatz-persistent-mark-sharp-sixfold-peak-and-break-density.md). For 3<C<6 set ρ=log₄(3/2) and w=log₄(C/(3/2))∈(1/2,1). Consider first the bare log-multiplier model (omit the affine carry). For an odd-source phase z∈[0,w] at each step, the evolution is z' = z+ρ−(a−1)/2 with a≥1. We ask for the minimum fraction of even a on a long admissible segment. The following measure gives a rigorous lower bound.

On the circle of length one put J=(w−1/2,1/2), K=J ∪ (J+1/2) modulo one, and R(z)=z+ρ mod 1. When the underlying rotation lands in J, the allowed sheet is 0; when it lands in J+1/2=(w,1), the allowed sheet is 1 (add 1/2 modulo one to get into [0,w]). Outside K both sheets are available. An even a switches sheets; an odd a keeps the sheet. The restriction a≥1 can only remove choices, so the induced count gives a lower bound without a transition-realizability assumption.

In detail, along any admissible segment the sheet relative to the underlying rotation must switch at least once between successive visits to opposite colors of K. Its lower asymptotic frequency is therefore at least
```
measure { z∈K : the first positive R-return to K lies in the other component }.
```
This set is a finite union of intervals: because K has nonempty interior, irrational rotation has bounded entry time uniformly from any start, and the first-return sets are obtained from finitely many translates. Hence rotation discrepancy gives the count uniformly in the initial phase. The measure is strictly positive: otherwise almost every point starting in J would avoid the other interval forever, contradicting density of its rotation orbit. Its exact computation uses only finitely many endpoint cuts.

For actual signed orbits, apply the bare lower bound in each block of a fixed large number of hops, shrinking the two open forcing arcs slightly so that an O(block length / minimum height) carry error cannot change the required sheets. Let block size increase and shrink the arcs less at sufficiently high bands to obtain the same lower bound in the arbitrarily-high, long-band limit. This gives an explicit quantitative version of forced breaks, not an exact optimum or a proof that a fixed orbit remains within such a band.

For an elementary explicit bound, consecutive forced visits to opposite colors already contribute. Their frequency is 2·max(0,(1−w)−(1/2−ρ))=2·max(0,1/2+ρ−w), since each forcing interval has length 1−w and the two starting points differ by half a turn. The full induced count also includes longer returns, and stays positive when this immediate lower bound vanishes.
