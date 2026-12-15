# Optimal robust polar readings with radius-dependent precision

The [released cone calculation](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M10674.lean#L26-L70) gives a squared-distance sum which, after removing the known quadratic part, is S(r)=E−2rA. [Nemenyi's constant-noise design](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0e4f08fb8d3dd32bf86e05c5760922fcfc6d7de0/sources/project11-polar-observer-sharp-outlier-radius-design.md) optimizes recovery of A with f arbitrary readings. If the absolute error budgets vary with radius, the effective spacing becomes a different metric. For positive affine budgets the optimum uses equally spaced *log error budgets*, not equally spaced radii.

## Exact result for arbitrary labelled uncertainties

At each clean index i, suppose the absolute error on S(r_i) is at most ε_i≥0, and at most f indices are arbitrary. Put m=n−2f. For a set I of m indices define
```
g(I) = min { (ε_i+ε_j)/|r_i−r_j| : i,j in I, r_i≠r_j } .
```
The empty minimum is infinite. If m≤0 use the empty set. Then the exact worst-case minimax absolute error in A is
```
(1/2) max_{|I|=max(m,0)} g(I).
```
For the upper bound two plausible interpretations share at least m clean indices; their affine difference has absolute value ≤2ε_i there. Subtracting any two such inequalities bounds the difference of their A-values by g(I). The midpoint of the extreme feasible A-values achieves the bound. For sharpness, fix a maximizing I and a slope-parameter difference a with |a|≤g(I). There is an intercept difference e with |e−2ar_i|≤2ε_i on I: the allowed intervals for e intersect pairwise by the definition of g, hence jointly. Report the midpoint of the two predictions on I, then split the other indices into the two groups of f on which each affine interpretation is clean. If m≤0 use disjoint clean groups of size n−f. As in the original argument a common intercept shift realizes both affine lines by two equal vectors in a Euclidean plane: for each line choose radial component A/2 and squared transverse component E/2−A²/4. This is an exact geometric minimax result even for arbitrary labelled uncertainties.

## Optimal radii for a positive affine error profile

Suppose ε(r)=α+βr>0 on [u,v]. For a<b the pair ratio (ε(a)+ε(b))/(b−a) increases with a and decreases with b, by derivatives 2ε(b)/(b−a)² and −2ε(a)/(b−a)². So only the two outermost radii of a common clean set matter. For β≠0 its value is
```
|β| coth( |log ε(b) − log ε(a)| / 2 ).
```
It decreases with the distance between the two radii in log-error coordinates. The fixed-design problem thus becomes the very same min-span optimization as the constant-noise observer, but in z(r)=log ε(r). Suppose m≥2 and put ℓ=m−1, K=floor((n−1)/ℓ) and T=|z(v)−z(u)|. Taking successive groups of ℓ steps gives min span at most T/K. Equality comes from repeating levels
```
z(r_i) = z(u) + (z(v)−z(u)) floor(i/ℓ)/K,   i=0,…,n−1 .
```
The exact optimum error is (|β|/2)coth(T/(2K)). If β=0, the same construction in r gives Kε/(v−u). The affine profile is a predetermined bound on each clean *offset sum*, not an assumption that a certified error budget proportional to the raw squared distances must be affine.

Example: take five readings with one bad reading, r∈[0,1] and ε(r)=1+3r. The sharp block design uses radii (0,0,1/3,1/3,1), where the error levels are (1,1,2,2,4). Its exact error is 9/2. Equal radial blocks (0,0,1/2,1/2,1) cost 13/2. This optimization tests the cone pairing with uneven measurement precision, not the arithmetic choice of the Project 11 pivot.

The [exact/noisy trace atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) separates injectivity from measurement correction; the [two-endpoint reflection test](https://github.com/eliottcassidy2000/abstract-structures/blob/0b59d3154b61d34aae103601292725a435b9993c/abstract-concepts/two-endpoint-residues-and-reflection-trapping.md) is a separate setting in which a transformed endpoint quantity, rather than the raw observation, is decisive.
