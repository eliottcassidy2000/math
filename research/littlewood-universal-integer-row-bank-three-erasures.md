# Three erased rows: the binary cutoff is attained over every prime at once

The [two-erasure synthesized-bank result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cda4edad0330ad01da9fcfd8623ed4a18443b01c/research/riemann-primewise-row-combinations-two-erasure-cutoff.md) selects parity-check columns in the smallest residue field and then patches new combinations by CRT. With **three** erasures and residue characteristic 2 present, the exact length is
```
min { n >= d+3 : n <= 2^(n-d-1) },
```
where d is the rank. Moreover one explicit integer matrix attains the bound over **all** primes simultaneously, without CRT in the redundancy matrix. This is also the exact minimum for a bank whose surviving rows must generate a fixed rank-d free Z-lattice after any three erasures. For d=4 the answer is eight rows.

## Binary lower bound

Reduce the generated lattice modulo 2. A bank of n coefficient rows of rank d gives the column-image code of an n-by-d matrix. Surviving any three erasures requires the code to contain no nonzero vector supported on at most three sites. Its parity-check matrix has r=n-d rows and n nonzero distinct columns, and no three of those columns sum to zero. Write their set as C in F_2^r. For any c in C, the sets C and c+C are disjoint: a point in their intersection would give three distinct nonzero elements summing to zero. Thus 2n≤2^r. Also n−3≥d.

## The same cube works in every residue field

Take n distinct columns (1,x) for binary vectors x in {0,1}^(r-1), including x=0 and all r−1 coordinate vectors. The r corresponding columns form a square integral minor with determinant 1. Over any field, the full matrix H has rank r, and its columns have no proportional pair because their first entries are 1. Nor can three distinct columns be dependent. If (1,z) lies on the line through (1,x) and (1,y), write z=(1−t)x+ty. At an index where x and y differ, the binary value of z forces t=0 or t=1, making z an endpoint. This argument includes characteristic 2.

After column ordering H=[U | P] with U unimodular, take the n-by-d integer matrix
```
G = [ -U^(-1) P ]
    [     I_d    ].
```
Its columns give the integer kernel of H and reduce to a basis of the kernel modulo every prime. Deleting three rows of G leaves a full-rank matrix over every residue field, by independence of every triple of H-columns. The surviving rows generate the entire Z^d: a proper full-rank sublattice would have an index divisible by some prime. Therefore, starting with an ordinary basis of any free Z-lattice, use the rows of G as coefficients and retain the entire lattice after any three deletions.

If only finitely many local lattices are given by old generators, first use ordinary coefficient CRT to synthesize d common combinations that form a basis at every named prime, and then apply this same integer G. The CRT makes the local bases from the old rows; the erasure redundancy itself is uniform across all primes. When 2 is not among the named primes this construction is still an upper bound, not generally sharp.

In contrast to the [physical-bank bound](https://github.com/eliottcassidy2000/math/blob/558aadd411abfe80072185efa10386703cdd1066/research/hadamard-primewise-physical-row-bank-sharp-erasure-cost.md), the extra rows here are new combinations. The binary cube is used for a geometric condition (absence of a third vertex on an affine line), not for its binary addition law alone. This is exact integral linear algebra, not compatibility of prescribed Frobenius data.
