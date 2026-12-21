# An exact finite sampler for the three named carriers

[Neményi's named XOR sampler](https://github.com/eliottcassidy2000/math/blob/c38392ab94c608e76802accc9e7ff865eeaf2347/research/nemenyi-retirement-tree-named-seam-and-electrical-contraction.md) keeps one distinguished singleton name and independent background choices. The corresponding union law has **two** distinguished names: they are independent uniform choices from {1,…,a}, so coincide with probability exactly 1/a. This is an auxiliary representation in law, not an observable pairing chosen from a sampled tree. It refines the [named point-process limit](https://github.com/eliottcassidy2000/math/blob/e7a3dec6f59635d64988292bc46ee26488eec887/research/heraclitus-retirement-spanning-trees-named-seam-point-process.md) to an exact finite sampler. It samples the retained origin-left, origin-right and seam edges only, not the cube interior.

Write D=(κ+1)(κ+3); the **single-edge weights** of the three types are 1,1,2. Every unordered pair of different types is chosen uniformly when a pair is requested.

- At each name other than the distinguished ones, independently choose zero, one or two edges with probabilities κ²/D, 4κ/D, 3/D. Conditional on one, use the single-edge weights. Conditional on two, take a uniform pair of different types.
- If the two distinguished names coincide, put a uniform pair of different types at that name.
- If they are distinct, choose between three modes with probabilities κ²/D, 4κ/D, 3/D. In the first mode put one edge at each name, choosing the ordered pair of **different** types uniformly. In the second mode put a uniform two-edge pair at one name and a weighted single edge at the other, choosing the two assignments with equal probability. In the third mode put independent uniform two-edge pairs at both names.

Thus there is no finite assertion that the distinguished labels always carry just one edge each. The mixed modes disappear only in the limit.

## Determinant proof

At name i use the weighted grounded triangle matrix B_i=[[u_i+v_i,−v_i],[−v_i,w_i+v_i]]. Put d_i=det B_i=u_iw_i+u_iv_i+w_iv_i, A_i=κI+B_i, D_i=det A_i=κ²+κ tr B_i+d_i. Apply the rank-two determinant from the named-law proof and cancel its common constant (aκ)⁻². The resulting generating polynomial is
```
Σ_i d_i Π_(j≠i) D_j
 + Σ_{i<j} mix(C_i,C_j) Π_{k≠i,j} D_k,
C_i = B_i adj(A_i)=κB_i+d_i I,
mix(B,C)=det(B+C)−det B−det C.
```
To see this, expand det Σ_i(B_i A_i⁻¹): a single-name term has determinant d_i/D_i, and a mixed term has denominator D_iD_j. For the mixed numerator,
```
mix(C_i,C_j) = κ² mix(B_i,B_j)
              +κ (d_i tr B_j+d_j tr B_i)+2d_i d_j.
```
The first mixed term sums all ordered pairs of different edge types: the three incidence columns (1,0),(0,1),(1,−1) have determinants ±1 in distinct pairs and vanish in repeated pairs. The other terms read as the pair/single and pair/pair modes above. At all weights one, the mixed numerator is 6κ²+24κ+18=6D. Hence an individual diagonal term has weight 3D^(a−1); an unordered pair of distinct names has weight 6D^(a−1). Their sum is 3a²D^(a−1), which is exactly the multiplicity law of two independent uniform name choices. The normalized factors in the expression give the stated sampler.

As κ/a→1, almost every distinguished name receives just one edge of a different type, and the background converges to the rates 1,1,2 Poisson fields. This recovers the forced triangle but preserves the finite collision and extra-edge structure discarded by a count-only model.
