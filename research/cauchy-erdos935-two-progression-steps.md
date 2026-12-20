# Two progression steps suffice at every width from nine

In [Gauss's center-weighted #935 bank](https://github.com/eliottcassidy2000/math/blob/4f1673a9632067085ebdacdcb8ddf3a656a8e81b/research/gauss-erdos935-weighted-triples-exact-all-widths.md), restrict the available progression differences to 1 and 2. The optimal exponent is still kχ/(2+λ) for k=5,6 and every k≥9, but it is strictly below that value at k=7,8. Thus step 3 is necessary at exactly those two widths among k≥5. This is conditional on the same height input as the original bank. It does not prove #935.

## Saturating the sites

A row with start i and step d has incidence weights (1,λ,1), with λ=2−√(5/2). Equality with the unrestricted exponent requires unit load at every site: the sum of the loads is (2+λ) times the packed row weight and each site caps at 1. Conversely these loads suffice. The width-5, -6 and -9 rows in the parent source already use only steps 1 and 2. They also tile 10, 11 and 12 by disjoint concatenation.

At width 13 give the paired starts (0,10),(1,9),(2,8),(3,7),(4,6) at step 1, and (0,8),(1,7) at step 2, the respective weights
```
(117−6λ, 84−50λ, −21+53λ, 93−38λ, 81, 45+6λ, 69−43λ)/162.
```
All are positive since 2/5<λ<1/2. In particular the smallest numerator is −21+53λ>1/5. Substitution using λ²=4λ−3/2 gives unit load at sites 0 through 6; reflection gives the rest. The five consecutive width templates 9 through 13 extend by adjoining width-5 blocks.

## Why widths seven and eight do not saturate

Reflect and average a putative cover. At width 7 let a,b,c be the row weights for step-1 starts (0,4),(1,3),(2), and d,e for the step-2 starts (0,2),(1). Sites 0 and 2 give a+d=1 and a+λb+c+(1+λ)d=1, hence λ(b+d)+c=0. This forces b=c=d=0 and a=1. Site 1 then gives e=1−λ, but site 3 has load λe<1.

At width 8 let a,b,c correspond to step-1 starts (0,5),(1,4),(2,3) and d,e to step-2 starts (0,3),(1,2). Sites 0 and 1 give d=1−a, e=1−λa−b. Sites 2 and 3 now give
```
(1−λ)b=(1−2λ)a+c+λ,
(1−λ)b+(1+λ)c+λ=(1+λ²)a.
```
Thus c=λa−2λ/(2+λ) and b=a+λ²/((2+λ)(1−λ)). Nonnegative c implies a≥2/(2+λ), which makes e<0. The packing polytope is compact (each row weight is bounded by either endpoint), so these failures force a strict deficit. The exact deficit is not needed to classify step 3's necessity.

## Archive and adjacent methods

- [Shared-height atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-height/README.md) suggested keeping the common normalization; only the packing menu is changed.
- [July strong tournament count intervals](https://github.com/eliottcassidy2000/math/blob/14b41eb6ce1dc5de3c6dc7c5a21f77da94a57d9e/04-computation/strong_h_spectrum_intervals_kps_S134.py) use a finite collection of overlapping intervals to extend a spectrum. Here the disjoint length templates can overlap in residues but not in sites, since capacity would be lost.
- [November construction atlas](https://github.com/eliottcassidy2000/math/blob/14b41eb6ce1dc5de3c6dc7c5a21f77da94a57d9e/05-knowledge/results/session295_construction_atlas_20261113/README.md) uses an exact observer envelope to retain what a weighted cover measures. Here total mass alone is insufficient; the boundary load equations detect two exceptions.
- [Five-sheet orientation hole](https://github.com/eliottcassidy2000/math/blob/14b41eb6ce1dc5de3c6dc7c5a21f77da94a57d9e/research/determinant-cover-five-sheet-doubling-saturation.md) separates fractional feasibility and integrality. The two obstructions here already hold fractionally, so multiplying inventories does not remove them.
- [Project 11 quadratic obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1f5eee4739b7407303d1448ecccc46527641f93f/research/nemenyi-project11-radial-quadratic-repair-obstruction-f32.md) also makes a global optimum imply all marked local equalities, but its 37-coefficient binary inconsistency test does not transfer to this nonnegative real capacity problem.
