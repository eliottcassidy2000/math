# Exact fibers and minimum caps of the hexagonal Pollock exchange family

[Weil's three-axis construction](https://github.com/eliottcassidy2000/math/blob/50917599c9ac7f0ae05f9749fb0de88893e32201/research/weil-pollock-odd-exchanges-exact-index-cap-table.md) gives correction D=4(x²+xy+y²)−1 for 2≤x<y. One can count **every parameter pair** giving D, and compute the best cap within this family without searching translations.

For an integer D such that N=(D+1)/4 is a positive integer, put
```
C(N)=Σ_{d|N} χ_−3(d).
```
The number of valid parameter pairs is exactly
```
(C(N) − 1[N is a square] − 1[N is three times a square])/2
   − 1[N=y²+y+1 for an integer y≥2].
```
There are no family members for other D. Thus certain represented Eisenstein norms still fail as corrections because their only representations are on a symmetry wall or the forbidden first row.

## Count

In the Eisenstein integers the norm corresponds to x²+xy+y². Unique factorization gives six associates per nonzero principal ideal. For a rational prime splitting mod 3, the exponent may be allocated arbitrarily to the two conjugate primes; an inert prime needs an even exponent; the ramified prime gives one option. Their Euler factors give C(N), so the integral representation count is 6C(N). The dihedral symmetries of the norm partition the plane into twelve open sectors, each equivalent to 0<x<y. The two boundary rays of this sector are x=0 and x=y. Each kind contributes six lattice points exactly when N is respectively a square or three times a square. Subtract them and divide by twelve. Removing x=1 deletes at most one remaining representative, because y²+y+1 is strictly increasing for y≥2.

## Caps

Writing s=x+y, the original two signed triples have doubled offsets
```
(3,4x−1,4y−1,−4s−1) and (−3,4x+1,4y+1,−4s+1).
```
With the minimum viable doubled center 4s+3, the actual indices are
```
(1, 2s+3, 2s+2x+1, 2s+2y+1),
(2, 2s,   2s+2x+2, 2s+2y+2).
```
They are strictly increasing when 2≤x<y. The largest index is exactly 2+2x+4y, and no smaller center gives all positive indices. At fixed N this is 2+2√(4N−3x²), strictly decreasing with x. Thus in the sorted sector the **largest** valid x gives the best cap in the family. Equivalently start with the largest integer x<√(N/3) and test whether 4N−3x² is a square of the right parity, with y=(√(4N−3x²)−x)/2>x.

For D=251, N=63=3²·7 gives C(N)=2. There is exactly one valid pair, (3,6), so the family cap is 32, with indices (1,21,25,31) and (2,18,26,32). Any prime D in this family is 11 mod 12, since the norm is 0 or 1 mod 3 and D is 3 mod 4 (the only prime exception to that argument would be 3, which is below the minimum family correction). None of this establishes infinitely many prime D or classifies odd exchanges outside the family.

## Archive crosswalk

- [March's Moser-ladder norm count](https://github.com/eliottcassidy2000/math/blob/6356eac08d87fc0d6ae307d1de5651748001275f/01-canon/theorems/THM-433-moser-ladder-unit-count-is-12-plus-6-eisenstein-ideals.md) supplies the ideal-count method; here the new step is removing exactly the non-distinct and forbidden-sector representatives.
- [March's cyclotomic tournament evaluations](https://github.com/eliottcassidy2000/math/blob/3b0c8d4b5af836c5c49bd00b6bd60ae75aad2143/05-knowledge/results/eisenstein_F_polynomial.out) put tournament values on the same norm lattice. Their value-realizability restrictions do not transfer to these odd axes.
- [July's Kershner bridge audit](https://github.com/eliottcassidy2000/math/blob/8ad759c3a796619ec80c715a17b09a2d4447fc6d/07-reflections/the-kershner-bridge-is-an-analogy-not-a-reduction-klein-S122.md) warns against transferring a Euclidean covering objective. Here the cap is the explicit linear span, not a hexagonal radius.
- The atlas [Pollock local/global distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/pollock-local-vs-global/README.md) keeps a family-specific correction count separate from a representation theorem.

These are exchanges with fixed lower moments, not coverage for either Pollock conjecture.
