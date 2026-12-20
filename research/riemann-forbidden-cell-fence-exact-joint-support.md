# Every lattice point in the three-color fence-tree count trapezoid is attained
Use the [one-forbidden-cell permutation chart and commuting Laplacians](https://github.com/eliottcassidy2000/math/blob/21a80cf7793f9f27c3cfb33fcf23f1065394b1ac/research/riemann-forbidden-cell-fence-all-size-joint-tree-law.md). Let m=n−1 and N=m²(m−1)!. The exact support of spanning-tree color counts (x,y,z) consists of all integer triples satisfying
```
x+y+z=N−1,  x≥m−1,  y≥m−1,  0≤z≤N−m².
```
In particular, Euler's [sharp unmarked maximum](https://github.com/eliottcassidy2000/math/blob/c7cbeddd207726c8d720c07abd1babc4bd5096d7/research/euler-restricted-permutation-fence-general-unmarked-tree-cap.md) is compatible with every horizontal count between m−1 and m(m−1) on that boundary, and the chart has no joint holes at intermediate z.

Proof: the independent categorical product has one factor per common nonconstant Laplacian eigenvector, with a color permitted exactly when its eigenvalue there is positive. Given (x,y,z), match the factors to x slots of color X, y of Y, z of Z. By Hall's theorem in its capacitated form it suffices and is necessary that the demand on every color subset S be at most the number of factors permitting some color in S (apply Hall to slot subsets). That number is the rank of the sum of the Laplacians of those colors, namely N minus the component count in their union.

For X alone the carrier of 0 is fixed, and the star transpositions permute all assignments on its other positions, so there are m components; Y is symmetric. X+Z still fixes the carrier and has m components, and Y+Z is symmetric. With Z alone both marks are fixed, and each remaining permutation fiber is connected, giving m² components. X+Y and the full graph are connected. The seven Hall constraints now reduce to the claimed trapezoid. This result is about abstract repair charts, not new prime occurrences.
