# Twenty-four: a structural atlas and the Mondrian scale spectrum

This supplements the [first-42 cross-index](https://github.com/eliottcassidy2000/numerology/blob/c04be7ad5190ae3e6e582c49352d04db211f2282/first-42-structural-cross-index.md) and the [existing 24 archive](https://github.com/eliottcassidy2000/numerology/tree/main/24). Exact constructions and shared mechanisms are distinguished from equal counts.

## 1. Group theory, combinatorics, and geometry

| Occurrence | Why 24 enters |
|---|---|
| Symmetric group S4; full tetrahedral symmetries; proper cube/octahedron rotations | A tetrahedron's vertices, or the cube's four body diagonals, are permuted faithfully. The alternating subgroup A4 of order 12 is the **proper tetrahedral** group, not the proper cube group. |
| Type A3 chambers, vertices of the usual three-dimensional permutohedron, transitive tournaments on four named vertices | They are the same carrier of total orders: each order is a chamber, a permutation vertex, and a unique acyclic orientation of the complete graph. Adjacent swaps give edges of the chamber graph. The 64 labelled four-vertex tournaments have orbit sizes 24,8,8,24: the two eight-orbits are a directed 3-cycle with a universal sink/source. |
| Oriented Hamilton cycles on five named vertices | Fix one vertex as the root and read around it; the remaining four vertices can be put in any of 4! orders. Forgetting traversal direction leaves 12. This S4 action really is the same total-order action. |
| Binary tetrahedral group 2T, isomorphic to SL2(F3) | The inverse image of A4 under the unit quaternion double cover of SO(3). Its elements are the 8 coordinate units and the 16 sign choices of (±1±i±j±k)/2 with all four signs independent. The normal quaternion subgroup has order 8 and quotient C3. This is **not** S4: its center has order 2. |
| D4 roots; vertices of the regular 24-cell; a 24-neighbor kissing configuration in dimension 4 | The vectors (±1,±1,0,0) in all coordinate positions give 6·4 roots. After rescaling, an orthogonal change of coordinates identifies them with the 24 Hurwitz units. The permutohedron is a different polytope: in particular it has dimension 3. |
| Binary octahedral group and triality | 2O has order 48 and quotient S4 by its center, with 2T the index-two preimage of A4. For the D4 root configuration, the order is instead 192 for the Weyl group and 1152 after triality; neither symmetry group of the root configuration has order 24. |

For the root/unit identification see [Dechant, Theorem 6.2](https://arxiv.org/abs/1205.1451) and the archive's [24-cell versus permutohedron code](https://github.com/eliottcassidy2000/math/blob/30f37c9adbc9d67d0f708cfddd52099362b97908/04-computation/cell24_permutohedron_s179.py). Explicitly, rotate the coordinate planes (1,2) and (3,4) by 45 degrees. A normalized root with both nonzero coordinates in one plane goes to a coordinate unit; one with a nonzero coordinate in each plane goes to four entries of size 1/2.

## 2. A genuine bridge: S4, monodromy and elliptic K3

The principal modular cover X(4) → X(1) has degree 24 and deck group PSL2(Z/4) ≅ S4. Reduction SL2(Z/4) → SL2(F2) has an 8-element trace-zero kernel, so the projective quotient has 6·8/2 elements. The images of the modular generators have projective orders 2 and 3, with product order 4. Thus the order-24 quotient is the spherical triangle group (2,3,4), i.e. the cube rotation group.

There is no elliptic stabilizer upstairs. The cusp generator T has order 4 in the quotient; its regular action gives six cycles of length four. The cover is genus zero by Riemann–Hurwitz: the ramification contributions over the two elliptic points and cusp are 12,16,18, giving 2g−2 = −48+46. The level-four modular elliptic surface has six I₄ fibers. Each contributes 4 to the Euler number, so e=24. In the Weierstrass description the Hodge line bundle has degree 2; the discriminant is a section of its twelfth power, hence has total zero order 24. Generic elliptic K3 surfaces with section have 24 simple nodal fibers instead. These are multiplicity statements, not 24 distinct nodes in every model. Compare [modular K3 models](https://arxiv.org/abs/1201.3633) and [reconstruction from a general 24-point discriminant](https://arxiv.org/abs/1805.01719).

The adjacent triangle groups explain what's special: at level 3 the corresponding deck action has 12 sheets and four cusps of width 3; at level 5 it has 60 sheets and twelve cusps of width 5. Level 4 has 24 both as cover degree and as total fiber multiplicity, not merely two unrelated occurrences. A second route to the K3 number is Noether's formula: K²=0, χ(O)=2, so c₂=24. Over C the Betti numbers are 1,0,22,0,1. The rank-24 Mukai lattice has signature (4,20), not the Leech lattice's (24,0).

## 3. Other exact mechanisms

- **Number theory / CRT.** 24 is the largest n for which every unit modulo n squares to 1. Any odd p|n must satisfy p−1|2 (so p=3); 9 fails on 2, and 16 fails on 3. CRT verifies 8·3 works. U(24) is C₂³, neither S4 nor 2T nor cyclic C24. Equivalently, the gcd of a²−1 over a≥2 coprime to 6 is 24, with 5 attaining the gcd. Also 1²+⋯+24²=70² (a different integer-square phenomenon). Arithmetic markers: 24=4!, τ(24)=8, σ(24)=60, φ(24)=8, λ(24)=2. Its binary 11000 has two set bits, so Rule 90 on the infinite line from one live cell has four live cells at time 24, by Lucas, in the unaliased row.
- **Modular forms / q-series.** With q=e^(2πiτ), Dedekind η starts with q^(1/24); translation τ→τ+1 contributes the primitive 24th root of unity. Thus the eta multiplier cannot disappear at a smaller positive power under translation. Δ=η²⁴ is weight 12 with trivial multiplier and leading term q; its next coefficient is −24. Its logarithmic q-derivative is E₂=1−24∑σ₁(n)qⁿ. These coefficients come from the same product, not extra independent coincidences. Analytically, −24=2/ζ(−1) and ζ(−1)=−B₂/2, so E₂'s divisor-sum normalization is controlled by B₂. Compare the [archived Tate discriminant](https://github.com/eliottcassidy2000/math/blob/de24642982a06107f1dd277b83b87ecee9ded248/05-knowledge/results/tate_norm_digit_integral_transfer_20261209.md).
- **Stable topology / characteristic classes.** The third stable stem is π₃ˢ≈C24, generated by the stable quaternionic Hopf class. This is the degree-three image of J; the order is the reduced denominator of B₂/4=1/24. The same rational coefficient, with sign and Pontryagin class, occurs in the degree-four Â term −p₁/24. This is a Bernoulli/characteristic-class bridge, not an identification with the Hurwitz group or the K3 sheet permutations. See [Adams, J(X) IV](https://doi.org/10.1016/0040-9383(66)90004-8).
- **Coding theory / sporadic groups / lattices.** Extended binary Golay is [24,12,8] and its coordinate-permutation group is M24, with point stabilizer M23. Its 759 octads form S(5,8,24): 759 = binom(24,5)/binom(8,5). The Golay code supplies glue for the A1²⁴ Niemeier lattice and a route to the rank-24 Leech lattice; the Golay code is not a 24-element group. There are 24 isometry classes of positive-definite even unimodular rank-24 lattices (23 with roots, one rootless). Rank is not class count. See the archive [Golay–Leech replay](https://github.com/eliottcassidy2000/math/blob/f74dea9e0faee5895ae8db9e752c132b052c762d/05-knowledge/results/session97_overnight_arithmetic_carriers_20261029/audit/check_leech_independent.py) and [Niemeier/Leech source](https://arxiv.org/abs/1910.04947).
- **Packing / modular forms.** The Leech theta series has weight 12 and no q coefficient. Therefore Θ=E₄³−720Δ; its q² coefficient is 196560. This is a concrete meeting of the Golay/lattice and discriminant stories. Rank 24 is also where there is a sharp Leech sphere-packing theorem, not because the Leech lattice has 24 nearest neighbors (it has 196560). See [Cohn–Kumar–Miller–Radchenko–Viazovska](https://arxiv.org/abs/1603.06518).
- **Graph theory / local geometry.** The square-sum graph on labels 1–24 has no Hamilton path in the [archive's order-24 audit](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/square_sum_ports_20261023/README.md). It is a different graph from the square-sum graph on the 25 primes below 100, which has 24 edges. Neither of these 24s is an S4 orbit or a Mondrian lower bound.
- **Formal expansion.** 1/24 is the fourth Taylor coefficient of exp(x) because there are 24 linear orders of four labels. The fourth moment coefficient of a characteristic function uses the same factorial, but it does not entail a C24 phase or a quartic obstruction. Keep this source distinct from 1/24 in B₂/4.

## 4. New exact check: the 24-piece Mondrian affine family

Sources: Freeman Slaughter's [pinned coordinates](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/construction/rectangular24_coordinates.csv) and [minimality scope](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/minimality/README.md). Exact replay gives one tile in every one of 156 grid cells and total area 212,889,600. The 24-piece construction is backed by exact arithmetic and has a separate Lean witness upstream; the reported exclusion of 2–23 is computer-assisted and not proved by that Lean witness. A separate 39- or 42-piece square construction is not a minimum argument.

Divide y and heights by 2. The resulting 16,128×6,600 layout has primitive axis grids, but has rotational collisions (1,11) and (2,18). Write its tile sides (wᵢ,hᵢ). Every positive diagonal scaling with integral coordinates is an integer pair (a,b) because the gcd of the axis coordinates and side lengths is one in each axis. All tiles have equal area and distinct widths; scaling cannot create a same-orientation collision. Exact failure ratios r=a/b are:
 
- A square tile i occurs iff r=hᵢ/wᵢ (24 distinct ratios).
- A rotated collision i≠j occurs iff r=hⱼ/wᵢ=hᵢ/wⱼ. Equal areas guarantee the second equality. Thus the 276 unordered tile pairs occupy **240** ratios: 208 single-pair, 28 double-pair and four triple-pair ratios (3/7, 4/7, 11/28, 12/35). Within one ratio the collision pairs form a matching: an image under swapping side lengths is unique. This is not an action of S4 on tiles.
- Exactly two ratios do both: 11/112 squares tile 16 and collides 22 with 24; 11/7 squares tile 17 and collides 14 with 20.
- The canvas is square at r=275/672, distinct from all tile failures. The gcd of the primitive dimensions is itself **24**. Thus square canvases in this family have side an integer multiple of 4,435,200, while allowing all tile tests to pass. This recovers the referenced square realization, not a new minimum-square theorem.
- To require a strictly rectangular canvas, forbid that last slope too. Altogether **263 rational rays** are forbidden. Under a scale-product budget B, the number of valid ordered scale pairs is exactly
  `sum_{a=1}^B floor(B/a) − sum_{p/q forbidden, reduced} floor(sqrt(B/(p*q)))`.
  The forbidden rays are disjoint, with points (a,b)=(kp,kq). Consequently only O(√B) of the Θ(B log B) integral scale pairs fail. At the first admissible area multiplier, 2, scaling by (1,2) works but (2,1) collides tiles 4 and 14.

Minimal replay (place the pinned CSV beside the script):

```python
import csv
from collections import defaultdict, Counter
from fractions import Fraction as F
from functools import reduce
from math import gcd
R = [tuple(map(int, row)) for row in
     list(csv.reader(open("rectangular24_coordinates.csv", newline="")))[1:]]
assert len(R) == 24 and {w*h for i,x,y,w,h in R} == {8870400}
X = sorted({v for i,x,y,w,h in R for v in (x,x+w)})
Y = sorted({v for i,x,y,w,h in R for v in (y,y+h)})
assert (X[0],X[-1],Y[0],Y[-1]) == (0,16128,0,13200)
assert (len(X)-1)*(len(Y)-1) == 156
assert all(sum(x<=u<x+w and y<=v<y+h for i,x,y,w,h in R)==1
           for u in X[:-1] for v in Y[:-1])
assert all(y%2==h%2==0 for i,x,y,w,h in R)
assert reduce(gcd,X) == 1 and reduce(gcd,Y) == 2
S = {F(h, 2*w):i for i,x,y,w,h in R}
C = defaultdict(list)
for i,x,y,w,h in R:
    for j,u,v,W,H in R:
        if i < j:
            assert F(H,2*w) == F(h,2*W)
            C[F(H,2*w)].append((i,j))
assert len({w for i,x,y,w,h in R}) == len(S) == 24
assert Counter(map(len,C.values())) == {1:208,2:28,3:4}
assert C[F(1)] == [(1,11),(2,18)]
assert C[F(2)] == [(4,14)]
assert F(1,2) not in C.keys() | S.keys()
assert set(C) & set(S) == {F(11,112), F(11,7)}
Q = F(6600,16128)
assert Q == F(275,672) and Q not in C.keys() | S.keys()
assert len(C.keys() | S.keys() | {Q}) == 263
```

**Research separation.** The abstract structures here are actions, phase orders, ranks, denominator obstructions, and projective collision loci. They suggest which information to retain in a search. The group order 24 does not force a 24-tile Mondrian minimum. The finite scale-family calculation leaves the general graph-exclusion problem unchanged.
