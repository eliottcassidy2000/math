# Named seam locations in random retirement spanning trees

[Neményi's count law](https://github.com/eliottcassidy2000/math/blob/b2b8a0e5aab725bea320aa8b84c70e85a89634c9/research/nemenyi-retirement-random-tree-seam-and-origin-law.md) prices origin and seam edges together. Here keep **which singleton coordinate** pays each edge, and split the origin edges into left and right. This is the unpadded union retirement core of active dimension a, not an unrestricted Erdős #600 statement. Use [Euler's exact boundary response](https://github.com/eliottcassidy2000/math/blob/088947f0bf248b73ca4586b75e17868ab496bb05/research/euler-erdos600-retirement-exact-spanning-tree-seam.md) κ(I−J/a), where κ=(a−1)/(1−2^(1−a))−1.

Place name i at i/a. The random named edges of a uniform spanning tree converge to the superposition of:
- independent Poisson point processes on [0,1] for left-origin, right-origin, and matching-seam edges, of respective rates 1,1,2;
- two additional edges chosen as a uniform spanning tree of the three-edge triangle on the two shores and the origin, with independent uniform locations on [0,1].

Thus the count dependence comes from the forced triangle, but its two names become independent in the limit. At finite a two edges can share a name, and the probability of any such collision is **8/a+O(a⁻²)**. This is a named refinement, not a claim that the finite carriers are independent.

## Exact weighted determinant and limiting locations

Set the three edge weights at name i to u_i,w_i,v_i, and put
```
B_i = [[u_i+v_i, −v_i], [−v_i, w_i+v_i]].
M = diag_i(κ I₂+B_i) − (κ/a)(J_a⊗I₂).
```
Ground the origin, use the weighted matrix-tree theorem, and eliminate both cube interiors. The exact joint probability generating function is det M divided by its value with every weight one. For nonnegative weights the 2×2 factors κI+B_i are invertible, so the rank-two determinant identity gives
```
det M = Π_i det(κ I+B_i) · det[I − (κ/a) Σ_i (κ I+B_i)⁻¹].
```
Take the weights from bounded continuous functions u,w,v on [0,1]. Write ū,w̄,v̄ for their integrals. Since κ/a→1, the log of the first factor divided by its all-ones value tends to ∫(u−1+w−1+2(v−1)). The difference between log det(I+B_i/κ) and tr(B_i)/κ is uniformly O(κ⁻²); summing gives o(1). The inner matrix in the second factor equals κ⁻¹(average B_i + O(κ⁻¹)), so its normalized determinant tends to (ūw̄+v̄ū+v̄w̄)/3. This formula holds even if the limiting determinant vanishes, by continuity of the determinant after the common κ⁻² rescaling. The first limit is the generating functional of the independent Poisson processes, the second that of the uniformly named forced triangle. Taking continuous weights exp(−f) supplies the joint Laplace functional and hence point process convergence.

## Exact same-name collision coefficient

Under all-ones weights the inverse diagonal block at name i is
```
C = (1−1/a)/ (κ I+B_*) + (1/a)/B_*,
B_* = [[2,−1], [−1,2]].
```
The divisions denote matrix inverses times scalar coefficients. The three edge vectors on the pair of retained coordinates are e₁, e₂, and e₁−e₂. The mixed determinant coefficient in two edge weights equals the determinant of the corresponding transfer-current submatrix; equivalently apply the rank-two determinant lemma to those weight increments. Any two of these vectors form a unimodular pair. Thus each particular edge pair on one name occurs with probability det C, and all three are impossible because they form a triangle. The expected number of collided names is exactly
```
3a det C = 3a [(1−1/a)/(κ+1)+1/a][(1−1/a)/(κ+3)+1/(3a)].
```
It is 8/a+O(a⁻²). For two distinct collided names there must be four specified edges. Their transfer-current matrix is positive semidefinite with every diagonal entry O(1/a); Hadamard's determinant bound gives O(a⁻⁴) per edge quadruple. There are O(a²) such quadruples. The first two inclusion–exclusion bounds now turn the expectation into the same probability to error O(a⁻²).

Summing the two origin rates and forgetting the names recovers the earlier Poisson(2) count. The transfer-current proof retains the names, just as the earlier Petersen seam distinguishes a recorded partner from an aggregate shore statistic.
