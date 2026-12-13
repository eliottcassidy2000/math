# Endpoint agreement: sharp hidden heights and exact probe clocks

The [endpoint-only false merge at prime 41](https://github.com/eliottcassidy2000/math/commit/ad469d3a58b5ce575b1f625741417ca346989a44) distinguishes folding current extrema from simply watching selected entrants. Here is a sharp quantification for arbitrary many marked samples, with a logarithmic-versus-linear distinction depending on their arithmetic geometry. A driver is F_c(x)=|x−c| with nonnegative integer c. The [earlier append staircase](https://github.com/eliottcassidy2000/math/commit/a81385fe24833f9b8a073fc3d09ce92c7884b452) constructs a tent wave on a dyadic-scale range; here the question is the shortest deadline for a prescribed collection of probe heights and what remains between them.

## Uniform samples: optimal log clock, exact undetected height

Choose m≥2 equally spaced probes a,a+d,…,a+(m−1)d with even d>0 and integer a≥0, on the same parity shelf. If all their final heights agree at b, every unprobed shelf height has final value within 2 floor(d/4) of b. This is just 1-Lipschitzness: distance to the nearest probe bounds the change. The bound is sharp even with common final height **zero**, and the smallest number of folds to send all m probes to zero is
\[
 1+\lceil\log_2 m\rceil .
\]
Moreover at this minimum clock one can realize exactly distance to the original probe lattice, at every height between the extreme probes.

**Construction.** Fold about the midpoint of the current extreme probes. The midpoint is integer since d is even. The m′ surviving probe values become an equally spaced progression of size ceil(m/2), with spacing d, so iterate until there is a single value v. Every midpoint is a reflection center of the current infinite probe lattice: if the lattice is a′+dZ, then 2(a′−c) is a multiple of d. Thus F_c preserves the distance to the lattice **as the lattice moves** (translate by −c and reflect, using its resulting symmetry). Finish with F_v, taking the lone probe to zero and its infinite lattice to dZ. For a point x in the original probe range, the final value y is nonnegative and ≤distance from x to the nearest original probe, since maps are 1-Lipschitz and all probes now map to zero. Meanwhile distance from y to dZ equals that very distance, and is at most y. Hence equality holds. For example six probes at 0,8,16,24,32,40 map to zero by the four drivers (20,12,4,4), while every midpoint between adjacent probes maps to 4.

**Lower bound.** Each fold has at most two preimages per value, and the last fold has just **one** preimage of zero. With t folds m distinct marked zeros therefore require m≤2^(t−1). This prices a terminal zero, not merely coincidence at an unprescribed value.

For just the two initial endpoints of a step-two shelf {0,2,…,2k}, equality of their final values in fact guarantees full image diameter at most 2 floor(k/2), attained by one midpoint fold. To see this even if unprobed outputs lie on both sides of the common value, the entire walk of output heights has total variation ≤2k and must spend at least twice its range to start and end at the same value. The diameter is even. Thus a first marked endpoint meeting can still hide a shelf with ceil((k+1)/2) distinct integers. Continuing to track the original endpoints will never distinguish that remaining shelf.

## Nonuniform samples: an exact linear clock

For every m≥2 there are m same-parity integer probes starting at zero for which exactly m folds are required. For instance take
\[
 \{0,2,2M,2M^2,\ldots,2M^{m-2}\},\qquad M>m^{m/2}+1.
\]
The upper bound m works for any same-parity probes: repeatedly fold about the midpoint of the current extremes, merging at least that pair and preserving the common parity property, then fold the lone surviving value to zero.

For the lower bound, if a word of t≥1 folds takes x to zero, unwind them to express x as a signed sum of those t drivers, with coefficients ±1 (the first coefficient is always +1). If t<m, the matrix of signs of the m probe trajectories has rank q<m. Select q independent rows including the nonzero sign row for the sample 0, then q independent columns in these rows. An extra row is a linear combination of them. The signed minors give a nontrivial integer row dependence with all coefficients bounded by q^(q/2), by Hadamard's determinant inequality, and the coefficient on the extra row is nonzero. Applying the dependence to the actual probe values produces a nonzero bounded-coefficient relation on integer powers of M: the extra row is not the zero sample. Such a relation is impossible, since the largest power with nonzero coefficient strictly exceeds the sum of all lower powers weighted by that coefficient bound. Therefore t≥m. This is a difference in the probe coordinates, not in sample count or final parity.

## Realizability and scope

These finite words of drivers can be genuine right diagonals of positive integer gap rows: start from the given diagonal and repeatedly fill the previous edge by sums of consecutive values. Taking adjacent absolute differences reconstructs the prescribed edge, and every top entry contains the positive first driver as a summand. For the constructions with m≥2 that first driver is positive. No assertion is made that such a reconstructed integer tape is a consecutive-prime tape. The result shows why gluing selected lifts and gluing the entire shelf are quantitatively distinct and why even more selected integer marks may not certify a binary apex.

Replayed 75,141 integer entrances for m=2,…,24 with even spacings 2,…,18 and three initial offsets, checking both the exact nearest-lattice output and the optimal construction length. The linear lower bound is symbolic.
