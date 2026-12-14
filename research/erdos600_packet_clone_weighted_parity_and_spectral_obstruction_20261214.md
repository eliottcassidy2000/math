# A weighted parity repair test and a spectral obstruction to small clearing sets

This compares two sides of the same actual-graph repair. A near-even triangle mark can still give a same-order gain despite uneven degrees. But a sufficiently expanding regular graph can rule out *every* small clearing set, even after optimizing the donors. Both statements concern the specified packet-clearing clone operation, not arbitrary repairs or the unrestricted Erdős #600 gap.

## Exact signed bill for imperfect marks

In a cap-one graph G on n vertices with e edges, select W of size k≤n/2. Write D(W)=Σ_{w∈W}deg(w). Let T_i count old triangles meeting W in exactly i vertices, and T=T₁+T₂+T₃. Clear all those triangle packets and place duplicate copies of k distinct surviving vertices into the cleared slots. Use the full blow-up: if both end vertices of a surviving edge are duplicated, include the edge between their copies. Every remaining edge had one page and can now see only one or two copies of that page, so the new graph has cap two with no uncovered edges.

Uniformly random donors among the n−k surviving vertices give the exact expected gain
```
R(k)(e−3T)−e,   R(k)=[n(n−1)−2k]/[(n−k)(n−k−1)].
```
Indeed a surviving edge's expected fiber product is 1+2k/(n−k)+k(k−1)/[(n−k)(n−k−1)] = R(k). In terms of vertex volume and the signed parity defect, T=D(W)/4+(T₁−T₃)/2. Thus the exact gain can also be written
```
G_regular(k) − R(k)[(3/4)(D(W)−2ek/n) + (3/2)(T₁−T₃)],
G_regular(k) = e k(n−3)(n−2k) / [2n(n−k)(n−k−1)].
```
The triangle parity penalty is signed: an odd triangle entirely inside W is a credit relative to the volume bill, not a second kind of crossing loss. The saving needs neither exact regularity nor exact parity.

For instance allow r exceptional triangle rows and suppose the other triangle equations have binary kernel dimension d≥16 log₂(2n). The [systematic shortening argument](https://github.com/eliottcassidy2000/math/blob/80030bf9ad6c63c809caeeb0716c2c6896c77f6d/research/erdos600_triangle_parity_large_kernel_quantitative_gain_20261214.md) still supplies d/16≤k and n−2k≥floor(d/2)≥d/3; it only used the code dimension. Here T₁−T₃≤r. If Δ≤(1+d/(36n))·2e/n, the degree penalty is at most half the ideal gain: after dividing by R(k), the ideal gain is at least e k(n−3)(n−2k)/(2n²(n−1)), at least e k d/(12n²) for n≥5; the volume charge is at most (3/4)k(2e/n)d/(36n)=e k d/(24n²). Thus the gain is at least **e d²/(384n²)−9r** (using R(k)≤6 for n≥4). In particular a linear dimension can tolerate a small fixed proportion of broken triangle equations and a small fixed degree spread. This does not establish such a shortened kernel on extremizers.

## Spectral obstruction, even with the best donors

Suppose instead G is d₀-regular, and every adjacency eigenvalue on the subspace orthogonal to the constants is at most ρd₀ with 0≤ρ<1/4. For every k-vertex set X, with x=k/n, the projection estimate gives
```
e_G(X) ≤ (d₀ k/2)[x+ρ(1−x)].
```
The exact inclusion–exclusion identity T=D(W)/2−e_G(W)+T₃ gives 3T≥(3d₀k/2)(1−x)(1−ρ). Under the full blow-up using an arbitrary k-donor set Y, the gain before paying for the clear is Σ_{y∈Y}deg_{G₀}(y)+e_{G₀}(Y) ≤ d₀k+e_G(Y), where G₀ is the surviving graph. Combining these two estimates, the net gain is at most
```
d₀ k [−1/2+2ρ+2(1−ρ)x].
```
In particular **no choice of W and no optimization of the donors yields a positive gain if k/n≤(1−4ρ)/(4(1−ρ))**. This obstruction concerns the same packet method, including edges between copies. It does not assume that W is a parity mark.

For the [Brouwer–Haemers graph](https://pure.uvt.nl/ws/portalfiles/portal/996688/structur.pdf), the normalized eigenvalues are 1, 1/10 and −7/20. On every direct power, the largest possible nontrivial positive eigenvalue ratio is at most max(1/10,(7/20)²)=49/400, and each old edge still has exactly one page by multiplication of codegrees. Thus clearing **at most 17/117 of its vertices** cannot win by this method, regardless of the donor set. The bound is not matched, and there are [profitable nonlocal replacements on these powers](https://github.com/eliottcassidy2000/math/blob/f8c09505914f4c7a3e55dd514d3fcb5abea21086/research/erdos600_brouwer_haemers_tensor_deletion_barrier_20261214.md). The two bottlenecks are different: positive repair needs unusual triangle concentration inside the cleared set, while expansion controls the internal edge counts of both the cleared set and the donor bank.
