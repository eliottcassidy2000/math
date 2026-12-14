# A cubic trace gives a three-halves partial-blowup bonus in Erdős #600

At every fixed interior dilation 1+η≤n/m≤2−η,
```
F_2(n) ≥ (n/m)² F_1(m) + c_η F_1(m)/sqrt(m) − 1/3
       = (n/m)² F_1(m) + m^(3/2−o(1)).
```
Here F_b is the extremal count with every edge in 1 through b triangles. The [previous general-discrepancy correction](https://github.com/eliottcassidy2000/math/blob/be646a5ef57db679ec82a7ccd125dba02025731f/research/erdos600_partial_blowup_positive_discrepancy_superlinear_correction_20261214.md) uses only average degree for an exponent 4/3. The new input is that a cap-one graph has only e/3 triangles, so the cubic trace remaining after removal of the constant direction is strongly negative. This excludes flatter normalized profiles at a bounded-gap order, but does not settle the conjecture at all orders.

## Project away the constant direction before reading the cube

Take a cap-one graph G on m vertices, average degree d=2e/m, with d≫sqrt(m) and d=o(m). These conditions hold for an F_1 extremizer by the usual [Ruzsa–Szemerédi lower bound and triangle-removal conclusion discussed by Erdős](https://www.renyi.hu/~p_erdos/1987-28.pdf). Put L=∑|d_i−d|. First suppose L≤10^(−6)e. Delete vertices of degree above 1.01d to obtain G_0. The total degree at the deleted vertices is at most 101L, since d_i≤101(d_i−d) there. The number deleted is at most 101L/(1.01d)<0.001m. Take any S in G_0 with N=floor(0.99m) vertices. The initial trim costs at most 101L edges and the further trim at most (m−N)1.01d. Thus the induced H on S has mean d_H≥0.97d for large m and maximum degree Δ_H≤1.01d, so Δ_H/d_H<1.05.

Write A for the adjacency of H and write it in the orthogonal splitting with unit first vector 1/sqrt(N):
```
A = [[d_H,w^T],[w,B]],       ||w||² = mean(d_H(v)−d_H)² ≤ d_H(Δ_H−d_H).
```
The compression B has norm at most Δ_H. The block expansion and the cap-one triangle count give
```
tr(B³) = tr(A³) − d_H³ − 3d_H||w||² − 3w^T B w
       ≤ Nd_H − d_H³ + 3Δ_H d_H(Δ_H−d_H)
       ≤ −c d_H³ .
```
Here each edge of H is in at most one triangle, so tr(A³)≤Nd_H even if H has unsupported edges; and Nd_H=o(d_H³). Also tr(B²)≤tr(A²)=Nd_H. Since the negative eigenvalues contribute at most |λ_min(B)| tr(B²) in absolute cubic mass, it follows that λ_min(B)≤−c d²/m. Thus there is a unit vector v perpendicular to constants with v^T A v≤−c d²/m.

## Convert the compressed negative direction into positive discrepancy

Let p=d/(m−1), and µ=λ_max(A−pJ). The matrix µI+pJ−A is positive semidefinite. Its entrywise square is also positive semidefinite, and equals
```
(μ²+2pμ)I + p²J + (1−2p)A.
```
Test it on v. Since p=o(1), (μ+p)²≥c d²/m. Also μ+p≥0, since A−p(J−I) has zero diagonal and hence zero trace. The top eigenvalue of that centered matrix is therefore at least c d/sqrt(m).

Apply [Janzer–Tomon–Yip, Theorem 1.9](https://arxiv.org/html/2609.37961v2#S1.SS4) to A(G_0)−p(J−I): every N-vertex principal submatrix passes the preceding bound, and |G_0|−N≥0.009m for large m. Pad the resulting vector by zeros on the removed vertices. There is u∈[−1,1]^m with
```
u^T M u ≥ c d sqrt(m),   M = A(G)−p(J−I).
```
This is the [exact-versus-noisy trace atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) in a finite graph: the raw cube is small and positive, but the cubic moment on the nonconstant block has a large negative contribution. The Schur square reads that contribution without discarding its orthogonality mark.

## Turn the score into a legal blowup

Put t=n/m, δ=min(t−1,2−t), s=mean(u), y=(u−s·1)/2, and D_0=∑ d_i y_i. Then y sums to zero, |y_i|≤1, M1=(d_i−d)_i, and
```
y^T A(G)y = (u^T M u)/4 − s D_0 − p||y||².
```
Choose x=t·1+εδy with the sign ε matching D_0. The fractional score Q=∑_(ij∈E)x_ix_j gains tδ|D_0|+δ² y^T A(G)y/2. The linear term pays for the centering term since |s|≤1. The last norm error is O(δ²d), less than the gain cδ² d sqrt(m). Thus the claimed order of gain holds without needing the lifted vector itself to have a balanced sign.

If instead L>10^(−6)e, put y_i=(sgn(d_i−d)−mean sgn(d_i−d))/2. Then ∑d_i y_i=L/2 and y^T A y/2≥−e. Taking x=t·1+βy, β=10^(−7)δ, gives gain at least tβ L/2−β²e≥cδ e, which also dominates cδ² d sqrt(m). This handles high imbalance without invoking a spectral claim about the whole graph.

Apply the [nonedge-pivot then clique rounding](https://github.com/eliottcassidy2000/math/blob/82fc58a7b169cbe16f10520ac62df39b007764be/research/erdos600_partial_blowup_positive_four_vertex_rounding_20261214.md) at loss at most 1/3. Positive multiplicities 1 or 2 keep every named triangle witness and create a true cap-two graph. At a bounded first-gap order n, the result forces F_1(n)/n²−F_1(m)/m²≥n^(−1/2−o(1)) for every fixed-interior parent m. It gives no upper bound on how many such uphill orders there are.

## Addendum: nearly doubling intervals with a shrinking endpoint margin

The proof in fact provides a universal c>0 in the correction cδ²F_1(m)/sqrt(m)−1/3, allowing δ to shrink. Use the [uphill-chain argument](https://github.com/eliottcassidy2000/each-problem/blob/5eeb6d94e2faccba6025412525d748a6aed1a6c2/erdos-600/macroscopic-clean-gap-windows.md) with this precise margin. For every fixed η∈(0,1/2) and ε>0, there are arbitrarily large m such that every integer n in [(1+η)m,(2−η)m] has first gap > n^(3/2−ε) (for ε≥3/2 use any smaller ε). More generally, fix 0<α<3/4 and 0<ε<3/2−2α. For arbitrarily large m, all integers n in
```
[m+ceil(m^(1/4+α)), 2m−ceil(m^(1/4+α))]
```
have first gap > n^(2α−ε).

Indeed on the shrinking interval δ≥m^(−3/4+α), so the bonus is at least m^(2α−o(1)). If every sufficiently large parent m had a child n in its indicated interval whose gap was at most the threshold, then a(n)=F_1(n)/n² would exceed a(m) strictly by the positive bonus less the threshold. Iterating such children gives an unbounded strictly uphill sequence from a positive a(m), contrary to triangle removal. The fixed-margin case is the same with δ≥η. This is a statement for infinitely many parent intervals, not all sufficiently large orders.
