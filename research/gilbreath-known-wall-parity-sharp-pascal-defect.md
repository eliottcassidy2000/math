# A known Gilbreath wall: the sharp defect charged by each known parity hole

The [near-dyadic band screen](https://github.com/eliottcassidy2000/math/commit/bdb36e377af0c6534e50bda8edba740bd9e9f973) first flattens a near-maximal cone to a low column and then forbids an interior defect larger than the budget. A simpler inequality skips this stopping column and simultaneously charges all first-column holes.

Assume every wall cell in the named cone is 1. Let x(r,c) be the full-gap value c columns off that wall, c≥1, and let b_i∈{0,1} be half the first off-wall values at rows r+i through r+c−1. The [uncapped positive-debt identity](https://github.com/eliottcassidy2000/math/blob/5dbcac410a1e7e51e10c5001a861622c2556cc9b/research/gilbreath_uncapped_wall_blocks_pascal_debt_erdos_20261213.md) gives the following exact parity-only relaxation:
```
2^c − x(r,c) ≥ 2 sum_(i=0…c−1) binom(c−1,i) (1−b_i).
```
In fact let e(u,j)=x(u,j−1)+x(u+1,j−1)−x(u,j) for j≥2. Every e is nonnegative; it is 0 on plus and twice the next-row parent on a legal minus. Then the difference between the two sides is exactly
```
sum_(j=2…c) sum_(i=0…c−j) binom(c−j,i) e(r+i,j).
```
Repeatedly expand x=A+B−e. These are exact binomial multiplicities, with no independence assumption. Every binary first-column pattern is legally realized by its choices from (1,1); using plus above it simultaneously attains the lower bound at every cell. Thus no improved lower bound using just that first-column pattern and the wall can hold in the abstract pinned-wall model.

## The two parents: a direct screen for any deficit, with no log term

For adjacent parents in column c with defects at most 2d, use the common first-column window b_0,…,b_c. Each zero in an interior slot i contributes 2·binom(c−1,i) to the left parent and 2·binom(c−1,i−1) to the right. Their maximum is at least 2(c−1) for every 1≤i≤c−1, when c≥3. Therefore all interior entries are 2 whenever d<c−1. This improves the exterior-only cutoff c≥d+floor(log₂ d)+3 to c≥d+2 (and the argument concerns simply the location of parity holes, without asserting all higher signs for larger d). More generally test both explicit weighted sums; they are the sharp joint parity relaxation, attained by one common plus assignment. To apply to a specified pair of target heights, require each weighted sum to be no larger than its specific defect.

For actual primes on an already established wall segment, the b_i are the left-column parities of the half-gap Rule 90 sheet. Read the Pascal transform of the named row to get them; then the above weighted test uses only prime residues modulo 4. At the first unknown wall cell the premise is not yet available, so this is a pruning result, not Gilbreath's conjecture or a global numerical cap. In terms of the marked K4 chart, summing actual local deficits with Pascal multiplicity is the chosen integer lift of the binary gate; the higher inverse signs contribute on separate named addresses, and their nonnegative debt cannot cancel a lower hole.
