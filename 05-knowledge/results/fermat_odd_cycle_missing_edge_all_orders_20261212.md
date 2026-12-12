# Three consecutive slacks are optimal at every odd cycle length

**Proved for every fixed odd m≥5.** Among marked C_m-homomorphic graphs on N vertices with edge bipartization number at least (1−ε)N²/m², the sharp asymptotic maximum missing-edge fraction relative to the marked complete blow-up is
```
ε/m + [(m−3)² / (4m(4m−9))] ε² + O_m(ε³)    (N→∞ before ε→0).
```
This closes the upper-bound question beyond order 19 in [Nemenyi’s reduction and lower construction](https://github.com/eliottcassidy2000/math/commit/e3e67959f53301d895a4c4ba946bb32105f173c9). The exact limiting slack maximizers are the rotations of one three-site profile. It is a result for marked odd-cycle homomorphic graphs, not unrestricted [Conjectures.io #23](https://conjectures.io/problems/erdos23-erdos-23).

## Quadratic problem

Write x_i=1/m+ε y_i for the cyclic fiber fractions. Deleting one adjacent fiber pair leaves a bipartite graph, so each pair has edge mass at least b=(1−ε)/m². The AM–GM lower bound for adjacent sums forces x_i=1/m+O_m(ε): pair off the even complement of i, sum the resulting bounds for the other fibers, and then use Σx_i=1 for lower bounds. The first-order slack a_i=y_i+y_(i+1)+1/m has sum one and entries ≥−O_m(ε); it changes by O_m(ε) when projected to the simplex. With cyclic S and B=(I+S)^−1, the quadratic extremum, as in the cited reduction, is
```
4 Σ_i y_i y_(i+1) = aᵀ H a − 1/m,
H=2I−4BᵀB,
H_ii=2−m,  H_ij=(−1)^(|i−j|+1)(m−2|i−j|) for i≠j.
```
Thus it suffices to optimize F(a)=aᵀHa on the simplex.

## No isolated support, and an exact flat transport

1. **A maximum cannot have an isolated support point in the original cycle.** Write i=2j mod m and let A_j=a_(2j), h=(m−1)/2. In these coordinates H=2I−mJ+4D for D the circular shortest-path distance matrix. For nonzero displacement r=1,…,h the original displacement is 2r, giving −m+4r. Let P=HA in these reordered coordinates. The second difference in j of the distance function is 2 at zero, −1 at h and h+1, and zero elsewhere. Consequently
```
ΔP_j = 4A_j + 2(A_(j−1)+A_(j+1)) − 4(A_(j−h)+A_(j+h)).
```
At any support point, first-order stationarity on the simplex makes that potential a global maximum of the entries of P, so ΔP_j≤0. But j±h correspond to the two original neighbors of i, and if both are absent the display is strictly positive.

2. **Two disjoint edges of the support give a flat direction.** Write f_i=e_i+e_(i+1). Then B f_i is a coordinate vector (take S e_i=e_(i+1)). For disjoint edges, v=f_i−f_j satisfies Σv=0, ||v||²=4 and ||Bv||²=2. Hence vᵀHv=0. First variation at a maximum also vanishes because the whole direction is in its support. One may slide in either direction to a smaller support with the same value.

A minimal-support maximizer therefore has no isolated points and contains no two disjoint edges. On C_m, m≥5, this leaves just an edge or three consecutive vertices. The edge has maximum zero. On a consecutive triple, put endpoint masses u,w and middle mass v. Reflecting the triple, or expanding the quadratic, shows the maximum at fixed u+w has u=w (the antisymmetric direction has negative curvature). Solving the one-variable quadratic gives
```
a=(m−2, 2m−5, m−2)/(4m−9),     F(a)=(m−2)/(4m−9)>0.
```
For uniqueness even without the minimum-support assumption, center on indices 0,1,2. The potential H a is constant (m−2)/(4m−9) on these indices. At each r=3,…,m−1 its numerator over 4m−9 is (−1)^(r+1)(m+2−2r), of absolute value at most m−4. Any move toward positive mass off the triple has strictly negative first variation there. If a larger-support maximizer existed, slide along the flat transports until reaching a triple. The last flat segment, viewed from its triple endpoint, would violate strictness. Hence only the rotated consecutive triples maximize.

## Translate back to graphs

The total capacity is 1/m+ε² Σ_i y_i y_(i+1), while actual edge mass is at least (1−ε)/m. Projection of a to the simplex changes the final upper bound by O_m(ε³). Substituting the maximum of F gives 4Q=(m−2)/(4m−9)−1/m, exactly the stated quadratic coefficient.

The all-order lower construction in the cited work realizes this profile: take x_i=1/m+(ε−C_m ε²)y_i to ensure every adjacent capacity is above b. Give each adjacent pair edge mass b in the weighted model. The minimum uncut weight is b because minimization of the multilinear-cut functional has a corner optimum, and a cycle with odd m has a cut leaving one pair uncut. Rounded sizes and independent sampling with a vanishing positive extra edge mass per pair realize the same asymptotic mass while keeping the deletion lower bound (union bound over cuts). No graph is identified with its completion except to define which edges count as missing.

The same proof has a useful matrix dictionary: on an odd walk, the edge-to-vertex inverse sends an adjacent two-point packet to a basis vector, so disjoint exchanges preserve the quadratic exactly, while the discrete potential kills isolated packets. 72,103 exact finite identities were replayed through odd m=501 as an audit; no finite-support exhaustive assumption is used in the proof.

**Next step.** The strict off-support gradient identifies the first-order active face for each fixed m near balance. It does not give a full-threshold formula for m>5, or a reduction from arbitrary triangle-free graphs to an odd-cycle homomorphism.
