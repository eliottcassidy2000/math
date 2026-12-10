# Correlated Frobenius probes recover what single-prime densities forget

**Status:** exact finite reconstruction and sharp two-versus-three-versus-four reading distinctions. Arithmetic realization by tame cyclic degree-p fields over Q. No unproved prime correlation is used.

Gauss showed that [every single-prime joint splitting pattern](gauss_frobenius_degree_matroid_cross_ratio_blind_spot_20261210.md) sees only the represented matroid. The minimal repair is to synchronize Frobenius readings before taking their density. Choose independent uniform X_1,...,X_s in the common elementary abelian Galois group V; at a marked row c read the same splitting board on Σ c_j X_j. This is an exact limit along independently sampled unramified rational primes by [Chebotarev](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf#page=6). A linear combination is the Artin symbol of the corresponding ideal product, not an ordinary residue degree at a composite. Alternatively choose an additional rational prime with the prescribed Artin symbol; this is a constrained probe, not an assertion about prime tuples at imposed additive shifts.

## Exact joint formula

Let A_i⊂V* be the span of the characters requested to split at row i, with coefficient vector c_i∈F_p^s. The all-split cylinder has probability
```
p^(-dim Σ_i (A_i ⊗ <c_i>)).
```
It is the kernel count of this joint linear constraint space. All probabilities with some nonsplitting are recovered by signed inclusion-exclusion, and the full board recovers this tensor rank. In particular independent rows see additive ranks only. Two rows, even proportional or zero, see no more than the matroid.

Three pairwise nonparallel dependent rows are equivalent, after rescaling and changing the probe frame, to X,Y,X+Y. The intersection defect is exactly
```
rank = dim A + dim B + dim C − dim(A ∩ B ∩ C).
```
Indeed the relation among (a,0),(0,b),(c,c) is (a,b,c)=(-c,-c,c). Over rank two the triple intersection is determined by the matroid: the subspaces are zero, lines or the whole space, and equality of character lines is known. This proves that the full board from any three linear probe rows, even based on more than two independent draws, cannot reveal a cross-ratio on a rank-two family.

## Four is sharp in rank two

Normalize the three anchor character lines to x,y,x+y; write the fourth x+λy. Ask the first field to split at X, the second at Y, the third at X+Y, and the fourth at X+tY. The first three force X=(0,u),Y=(-u,0), so the last holds iff (λ−t)u=0. The cylinder is p^(-4) for t≠λ and p^(-3) for t=λ. If one excludes the joint identity, the alternatives are zero and (p−1)/p^4. Equivalently the whole pencil has one marked row where the fourth reading flips. With three fixed anchors this recovers every other marked line, not just an unordered anharmonic orbit.

For Gauss's p=11 fields with λ=2 or 3 and site generators 5 mod 23 and 2 mod 67, a literal four-prime test is
```
role       rational prime   site exponents     (x,y)
X                    929          (10,1)       (0,1)
Y                    127          ( 9,1)      (-1,0)
X+Y                   53          ( 8,2)      (-1,1)
X+2Y                  31          ( 6,3)      (-2,1)
```
The first three assigned fields split in both families. The fourth field splits at 31 iff λ=2. The table is checked by reducing q^((ell−1)/11) and matching powers of the generator at each site.

## Three is sharp already in rank three

Take six projective character points in the chart (a,b,1) over F_11. Use pairs
```
(1,0),(2,0)    |    (0,1),(0,2)    |    (2,2),(3,3),
```
and for the second family replace (3,3) with (1,3). Every one of the 20 triples in each is independent (equivalently, no three of these affine points collinear modulo 11). Thus both are U_(3,6), but the three pair spans intersect in the marked line <(0,0,1)> in the first family and in zero in the second. The three-row cylinder probabilities are 11^(-5) and 11^(-6). The matroid sees the rank within and between every pair of these spans; it misses concurrency of all three.

Realize both as cyclic degree-11 fields with common discriminant (23·67·89)^10, by identifying the three site inertia generators 5,2,2 with the independent vectors (1,0,1),(0,1,1),(0,0,2). Every character evaluates nonzero on all three. The magnitude of the tame conductor exponent is therefore the same at every site in every field, and both families have the same compositum. For X=(0,1,0), Y=(-1,0,0), X+Y=(-1,1,0), choose the rational primes 8969,20599,1601, respectively, with site exponents (0,1,5), (10,0,6), (10,1,0). Both fields of the final pair split at 1601 in the first family, while in the second its changed point reads 2 modulo 11. There is no inference from the one-prime marginal law to this marked test.

## All ranks: a finite sufficient comparison design

Choose a marked basis of r characters and take r independent probe vectors X_i. Condition each X_i to split on the other basis fields and not split on basis field i. This event has positive probability and makes the X_i a dual frame with independent nonzero diagonal rescalings. Plain readings at X_i give the coordinate support of every character in the random frame. For each queried pair i,j, add readings at X_i+tX_j for all nonzero t, with one t optional to omit: where the two evaluations are nonzero there is exactly one t at which splitting occurs, and if omitted it is inferred. This recovers the ratio of those coordinates. It suffices to use edges of a graph which induces a connected subgraph on the support of each marked character; one can choose that graph from the single-prime matroid using any marked basis. Along its paths multiply ratios, so the observation recovers the entire marked projective family up to one shared change of frame. In particular r+(p−2) binom(r,2) rows always suffice, even for p=2 when a support already identifies the line. For a fixed connected support the recovered object is independent of the selected spanning tree by the exact product-around-cycle identity.

This is a gluing model rather than an absolute shtuka: the row spans are chart tests, the tensor rank reads the excess on a dependent comparison, and the ratio product checks compatibility on loops. In this tame finite setting there is a precise distinction between marginal densities, a three-way incidence defect, and complete marked transport.
