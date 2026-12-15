# Seven fixed fresh reads suffice for the named hinge

The [fresh adaptive optimum](https://github.com/eliottcassidy2000/math/blob/bbe5631c20988bb9aec9c8c0d31cf272f45a5cc2/research/project11_hinge_fresh_one_lie_requires_six.md) is six. The fixed optimum is **seven**, even with freshness and without a supplied common scalar. The [earlier fixed lower bound](https://github.com/eliottcassidy2000/math/blob/e38af62fa406aad9058ae5372a1a3470f9af720e/research/project11_actual_frobenius_offset_three_named_reads_20261215.md) gives seven even when repeats are allowed, so it suffices to replace the repeated reads by genuinely different projective directions.

Use the centered quotient equations
```
center y=0;  pair P x−y=0, x+y=0;  pair Q x−2y=1, x+2y=1.
```
Write z=0 for the centered common scalar, not assumed of the coherent input. Read all five displayed equations, and add the two shears x−y+z=0 and x−2y+z=1 at the respective phases. The seven pairs (phase, projective covector) are distinct.

A coherent point can satisfy at most two of the four noncentral equations. If it misses the center, it therefore already disagrees on at least three of the five original reads. If it is on the center and at neither junction, it misses all four noncentral directions. At a junction it satisfies exactly the corresponding pair of original noncentral equations. For z=0 both added shears have the same truth values as their parent equations, so the shear from the opposite pair supplies a third mismatch. For z≠0 the shear from the matching pair instead supplies the third mismatch. Thus no coherent point lies within distance two of the reference word. Its one-lie ball is disjoint from the reference's, proving the claim.

The role of the center is to reserve the two-shear test for exactly the two junctions. Off the center the original five forms alone already have the target distance. This is a fixed bank in each named separation chart, not a bank of common native covectors across separations.
