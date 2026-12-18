# For fixed-moment cubic-length intervals, two reflection centers cannot suffice

The [fourteen-slot fixed-moment construction](https://github.com/eliottcassidy2000/math/blob/b61d4836abcad65c055fbdd2186bf34d71fdecfb/research/pollock-fixed-fourteen-slot-distinct-cubic-intervals.md) uses exactly three reflection centers. That feature is necessary within the paired architecture, not a convenience of the proof: **for any fixed number of symmetric pairs, using at most two centers produces o(S³) distinct shifted tetrahedral totals at fixed index sum S and fixed squared sum Q**, uniformly in Q. The centers may vary arbitrarily from representation to representation. Thus no such chart can fill a cubic-length interval at cube-root height. This does not exclude unpaired or otherwise unrestricted five-term witnesses.

## The two-center divisor

Let n=2k be the number of index slots. Write J=Σ F(x_i), F(x)=(x³−x)/6, and attach to its two-moment fiber the exact centered cubic numerator
```
W = Σ_i (n x_i−S)^3
  = n³(6J+S) − 3n² S Q + 2n S³.
```
It is an injective affine read of J. For a pair at center a with offset u, write U=n a−S. Its contribution is 2U³+6U n²u². If r pairs are at a and k−r at b, with gap d=|a−b|, then the two values of U are 2(k−r)(a−b) and 2r(b−a). Thus each contribution is divisible by d, with magnitude O_k(dS²) because all indices are positive, d≤S, and |u|≤S. For a single center W=0. For two distinct centers,
```
d | W ,       |W| ≪_k d S² .
```
The divisibility is integral, not just a constraint on rational representations.

Fix any ε>0. If |W|≤ε S³ then injectivity and the fixed spacing 6n³ give O_k(ε S³+1) possible J. Otherwise the gap lies in an interval [c_k ε S,S] and |W|≪_k S³. By [Ford's dividend-window theorem, Corollary 2](https://annals.math.princeton.edu/2008/168-2/p01), integers of size O(S³) having a divisor in any fixed-multiple window around S are o(S³). One can also cover [c_k ε S,S] by finitely many dyadic windows and use Ford's (y,2y] case, since y≍S≪(S³)^(1/2). This handles either sign of W. First take S→∞ and then ε→0. The constants and the o bound are independent of the squared moment Q and the chosen centers.

## What the third center changes

At fourteen slots, the [actual interval bank](https://github.com/eliottcassidy2000/math/blob/b61d4836abcad65c055fbdd2186bf34d71fdecfb/research/pollock-fixed-fourteen-slot-distinct-cubic-intervals.md) places one moving pair at m+d, a three-pair star at m+1, and another at m. Its sum and square total are fixed, but its cubic read is C+d t²+η. The extra coefficient-one term η supplies the fine steps that the two-center divisor window prohibits. Hence **three is the exact minimum number of centers** for a fixed-number paired construction with a cubic-length consecutive interval in a two-moment fiber. This conclusion is about the count of center types, not the minimum number of slots.

This extends the [fixed-skew divisor-window test](https://github.com/eliottcassidy2000/math/blob/6dcd22515e78b8949762a65e3b215effbf58c1b2/research/pollock-clebsch-skew-divisor-window-and-sharp-prime-cutoff.md): instead of a finite palette of allowed skew, the skew is unrestricted but still constrained by a divisor of the physical center gap. It complements the [Eisenstein fiber cardinality bound](https://github.com/eliottcassidy2000/math/blob/853c2e16af08ea18fada1beda302bab9ec4eabcc/research/pollock-fixed-moment-fiber-slot-and-parity-obstruction.md), which restricts slots without assuming any center decomposition, and the [octahedral common-root torus](https://github.com/eliottcassidy2000/math/blob/2c035de497e953a56b7be9239c218f62542b176a/research/pollock-mixed-smooth-center-common-torus-certificate.md), which restricts selection of centers rather than counting values inside a fixed two-moment fiber.
