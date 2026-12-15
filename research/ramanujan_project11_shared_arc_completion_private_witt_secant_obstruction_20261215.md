# A unique residue completion can have no named Witt secant witness

The [one-short arc completion](https://github.com/eliottcassidy2000/math/blob/f0d4f6af83a0f6fbabac50926e5b3d41fcb5b5e9/research/ramanujan_project11_witt_one_short_arc_completion_20261215.md) locates a forced residue point X as the common point of the short secants. The [private Artin–Schreier Smith obstruction](https://github.com/eliottcassidy2000/math/blob/089b6a38f995041dba7a0abc5a8b7de77855cd5b/research/project11_witt_artin_schreier_all_named_affine_relations_smith_jump.md) answers a more restrictive question: can the witness keep the labels of those secants when their points project into one fixed degree-p Witt orbit?

Work over the base scalar ring Z_p/p². Assume X projects to one orbit phase, and m of the S-points on a given short secant project to distinct other phases in the same private Artin–Schreier coordinate. To keep the completed secant as an affine line with base coefficients, at most one of those m old marks may remain fixed to its private orbit phase. The same holds for any simultaneous bank of completed secants, so at least the sum of max(m−1,0) over the short secants must release their private marks. This is a necessary lower bound, not a sufficient construction on the full chart.

Indeed, if two old points with distinct phases i,j remain, the candidate phase k is different from both. The reduction of the chord relation uses the scalar t=(k−i)/(j−i) in F_p. Any lift of t gives a primitive relation on the orbit triple, ruled out by Smith factors (1,p,…,p). The first failed digit is exactly the second one. The sum of releases follows because the short secants partition the old arc.

There is also a canonical *certificate* using divided differences, while the undivided incidence itself fails. With d=F(y)−y and d_j=F^j(y)−y, take
```
[(d_j − j d)/p] in F_(p^p) / F_p·a,  j=2,...,p−1.
```
These p−2 classes are linearly independent: replace each column d_j by d_j−j d, divide those columns by p, and use the scaled basis from the Smith proof. Changing coefficient lifts changes the divided residual only by a multiple of a. Thus each nonzero residue affine dependency has a nonzero, well-defined transverse witness. A primitive collinearity witness and an obstruction witness are different uses of the same divided differences.

If two secants can use auxiliary marks outside that private orbit, this argument no longer rules them out. Nor does it rule out the [shared-coordinate lift in the degree-60 example](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1b9a96ef2512e691c073491cd631c01cb9c23d64/notes/project11-degree60-witt-line-shared-axis-hensel.md), which changes the admissible coordinate and common ratio. No arithmetic lift follows from residue uniqueness alone.
