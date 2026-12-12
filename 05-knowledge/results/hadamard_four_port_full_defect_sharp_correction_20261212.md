# The four-port full defect has a sharp negative n^(3/2) correction

For any doubly regular tournament S of order n, let E_min(n,S) be the least squared directed-triangle pair defect over regular extensions by four vertices. The [leading full defect theorem](https://github.com/eliottcassidy2000/math/commit/704da84bf09d6288e77be3a57691fffa4f6f6af2) gives 11n²/24+O(n^(3/2)). Its error scale is genuine and one-sided:
```
E_min(n,S) = 11n²/24 − Θ(n^(3/2)),
```
with positive absolute constants uniform in the doubly regular core, for sufficiently large n. This addresses the full defect, not just the [old Gram block](https://github.com/eliottcassidy2000/math/blob/6b72df114ad8335aee59de1c3f8c5321a7016392/05-knowledge/results/hadamard_doubly_regular_four_port_defect_lattice_20261212.md).

## A three-coordinate flux formula

Let V have columns (1,1,−1,−1), (1,−1,1,−1), (1,−1,−1,1). Write the old/new contact matrix as C=XVᵀ, with each row of X a signed coordinate vector. Let k_i be its three type counts, x=Xᵀ1 their signed totals, T=Xᵀ S X, and let D be the skew matrix on the four new vertices. Full regularity is equivalent to D1=Vx. Set D₀=VᵀDV/4.

In the orthonormal new-coordinate basis (1/2,V/2), the cross block of the residual Q=(ambient skew)²+(n+4)I−J becomes
```
Q_old,new = [2(Xx−1), 2(SX+XD₀)].
```
The old-block squared norm is 16(Σ k_i²−n). Since SSᵀ=nI−J, the cross-block squared norm is 4n²+16Σ_{i<j}T_ij(D₀)_ij+O(n). All remaining contributions to that block are O(n) because D and x have uniformly bounded entries. The new block is nI−CᵀC plus bounded terms; its squared norm is −4n²+16Σ k_i²+O(n), using tr(CᵀC)=4n and the three nonzero Gram eigenvalues 4k_i (repeated zero eigenvalues are harmless). There are two cross blocks in the full norm. Dividing by 32 gives
```
E = n²/8 + Σ k_i² + Σ_{i<j} T_ij (D₀)_ij + O(n).
```
All estimates are uniform over legal C,D. The spectral bound ||S||=√n gives |T_ij|≤√(n k_i k_j), hence the lower bound.

## A legal fan choice gains order n^(3/2)

Choose type sizes k₁,k₂ even and k₃ odd, all within O(1) of n/3. Use signed totals x=(0,0,1). There is a fixed legal new board:
```
D = [[0,-1, 1, 1],
     [1, 0,-1,-1],
     [-1,1, 0,-1],
     [-1,1, 1, 0]].
```
It has D1=Vx and the upper-triangle entries of D₀ are (1,2,0). We will achieve T₁₂≤−c n^(3/2), with T₁₃ no larger than O(√n).

Pick the three supports I,J,K uniformly with the prescribed sizes. Give I a uniformly random pairing and assign each pair opposite signs, independently choosing which endpoint receives +. This produces a balanced x₁ on I. For two distinct rows j,l in J, let d=S_{j,*}−S_{l,*}. Off j,l its entries are 0,±2; the doubly regular Gram identity gives their squared sum 2n−2 and their mean of order 1/n. Conditional on j,l∈J, each random pair in I is a uniform pair in the other n−2 positions. For the signed contrast (S x₁)_j−(S x₁)_l, the conditional second moment over the sign choices is V' = Σ_pairs(d_a−d_b)². Hence E V' is at least a fixed positive constant times n, and always V'≤16k₁/2. A sum of independent random signs with this second moment has expected absolute value at least c√V': its fourth moment is at most 3(V')², so Cauchy–Schwarz applied to the event where its square exceeds V'/2 gives a fixed positive probability for that event. Averaging √V'≥V'/√(8k₁) yields
```
E |(S x₁)_j − (S x₁)_l|  ≳ √n  conditional on j,l∈J.
```

For an even-size list on J, its maximum dot product with a balanced sign vector is the sum of distances to a median. That is at least the sum of all ordered pair distances divided by 2k₂. Summing the conditional estimate over all j,l in J therefore proves that some supports and x₁ admit a balanced x₂ on J with |x₂ᵀ S x₁|≥c n^(3/2). Flip x₂ if needed so that T₁₂=x₁ᵀ S x₂ is negative. This keeps its signed total zero.

Finally choose a uniformly random sign assignment on K with signed total one. Its mean vector on K is 1/k₃. Thus E[T₁₃]=x₁ᵀ S(1_K/k₃)=O(√n) by ||S||=√n. Choose a realization no larger than its expectation. The T₂₃ coefficient in this D₀ is zero, so it adds no constraint. These choices are an actual regular extension. Using Σ k_i²=n²/3+O(1) in the flux formula yields the claimed negative correction.

The mechanism is a genuine interaction of the two fans with the old arcs. Keeping only the integer-rounded old Gram block cannot see it, even for populations balanced up to a bounded number of rows.

## General fixed fan size

[The subsequent seminar extension](https://github.com/eliottcassidy2000/math/commit/3ce0d6d765d9ae155a56cc5675f126d317530cc0) uses the same gain for every fixed even t≥4. This isolates the true threshold: the bilinear skew interaction needs two distinct balanced fan directions. At t=2 the balanced fan space is only one-dimensional, so the interaction vanishes identically. At t=4 the displayed three-coordinate formula additionally identifies the signed flux that can be optimized at each finite core.

## A joint ceiling for the leading gain

For four ports and balanced type counts k_i=n/3+O(1), the magnitude of the signed flux is at most (√5/3)n^(3/2)+O(n), uniformly over legal new boards. In fact let U have the three columns X_i/√k_i. They have disjoint supports and norm one, so UᵀU=I. The compression A=Uᵀ(S/√n)U has operator norm at most one. For a real 3×3 skew matrix, that operator norm is exactly the Euclidean norm of its three upper-triangle entries. Hence the normalized three fluxes cannot all be made large independently: Cauchy–Schwarz gives the stated ceiling with the norm of the three upper-triangle entries of D₀ in place of √5. To bound that norm, the orthonormal new-port basis gives ||D||²_F=12=2||x||²+||D₀||²_F, and x is a nonzero integer vector (the four-port skew matrix has odd row sums), so ||D₀||²_F/2≤5. Both the normalization and the O(n) error remain valid when the counts are O(√n) from n/3. [The balanced-exchange theorem](https://github.com/eliottcassidy2000/math/commit/eabcb74094e32b954b46e609daf95acb54b17c98) makes this ceiling applicable at the actual optimum. In particular E_min≥11n²/24−(√5/3)n^(3/2)−O(n), without asserting that the constant is attained.
