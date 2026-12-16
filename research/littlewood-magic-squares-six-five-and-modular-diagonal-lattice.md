# Why 6 and 5 appear in magic-square counts, and what cyclic diagonals change

Source: [Counting normal magic squares and sampling them exactly in polynomial expected time](https://hexagonmath.org/pdf/2612.02747), Theorem 1 and §§1–3. This is a reading of the reported asymptotic and an exact extension of the *lattice and central Fourier calculation*, not an independent proof of the preprint's minor-arc estimate or sampler. The denominator formula in the paper is equivalently
```
M_n ~ (n²)! · (n/e) · (6/π)^n · n^(−5n).
```

## 6 is a variance; 5 is growth in that variance times a line length

Put N=n². The discrete population 1,...,N has variance (N²−1)/12. For a uniformly random permutation, distinct cells have covariance −(N+1)/12, and on centered cell weights the covariance is scalar τ²=N(N+1)/12. A long row or column has squared centered incidence norm n−1; the characteristic variance scale is nτ². Therefore
```
2π nτ² = (π/6) n^5 (1+n^−2).
```
The 6 is 12/2, where 12 is the population variance denominator and 2π is the Gaussian normalization. The exponent 5 is four powers of n in τ² from the n²-sized alphabet, plus one power of n from a line of length n. There are 2n independent tests with the two main diagonals included, so the Gaussian exponent is n. Removing the two diagonal tests gives the reported magic/semimagic ratio 6/(π n^5) to leading order. This is not the 6 from the hexagon or the 5 from a particular small board.

The n prefactor reflects the two dependent total-line reads: the row and column Gram blocks, with one line omitted on each shore, are nI_(n−1)−J and have determinant n^(n−2) each. For the two fixed diagonals the centered Gram block has diagonal n−1 and off-diagonal 0 (odd n) or −1 (even n). Thus the exact Gaussian density is (2πτ²)^(-n) n^(−n+2)/sqrt((n−1)²−1_(2|n)). The factor e^−1 is not Gaussian: the paper's fourth-cumulant correction splits as −3/5 (single-coordinate population fourth moment 9/5) and −2/5 (the dependence from sampling without replacement). The paper's genuine *small-order* 5 is different from the exponent 5: the usual magic-test cell lattice first has index one at n=5, versus 3 at n=3 and 2 at n=4.

This is the same delete-one incidence algebra as a reduced Laplacian of a complete graph: deleting one vertex from nI_n−J_n gives the row Gram block and its determinant n^(n−2) is Cayley's tree number. With two shores the determinants multiply, much like the cofactor bookkeeping in marked Petersen tree repairs. Here the cofactors normalize a Gaussian; no spanning tree count enumerates magic squares.

## New exact lattice for marked cyclic diagonals

As a direct test of the [modular square-array and tournament dictionary](../05-knowledge/results/paired_tilings_multiplication_wedge_20261209/README.md), label the grid by Z/n on both axes. In place of the two usual diagonals, mark k<n cyclic transversals j−i=s, s∈B. Keep every row and column except the anchored row and column 0. Let U be the unmarked shifts (nonempty), choose s₀∈U, and put
```
g = gcd(n, {s−s₀ : s∈U}).
```
The integer lattice of cell-vector differences has cyclic quotient of order exactly g. This depends on the placement of unmarked shifts, not their number alone.

Proof: write a character on the output lattice as row phases a_i, column phases b_j (a₀=b₀=0), and marked phases c_s (zero for unmarked shifts). The character annihilates every cell-vector difference iff a_i+b_j+c_(j−i) is constant, say λ, in R/Z. Translating both i and j by one gives a_(i+1)−a_i=α and b_(j+1)−b_j=−α for one α with nα=0. Then a_i=iα, b_j=−jα, λ=−s₀α, and c_s=(s−s₀)α on marked shifts. Every unmarked equation is (s−s₀)α=0. Thus all characters are exactly α of order dividing g, with no free character; duality proves the claim. If all n shifts are marked, the same proof leaves λ free and α n-torsion, giving quotient Z⊕Z/n; the free relation is the total of the shift sums.

There is a sharper *target* check. The label sum is nL with L=n(n²+1)/2. Evaluate the above characters on the target minus the constant-cell baseline: they vanish exactly when g divides L·n(n−1)/2. Thus the normal equal-sum target is in the affine cell lattice except when n≡2 mod 4 and g is even. This is a necessary lattice test, not a sufficiency statement for a permutation solution. To see the stated equivalence, g divides n, and the product has at least v_p(n) for every odd prime p. At 2 it also has that many bits unless v₂(n)=1, in which case the product is odd. In order 5, leaving any two shifts unmarked kills the index since 5 is prime. In order 6, leaving all three even shifts unmarked gives index 2 and **no normal solution with the three odd shifts marked**. A direct witness: the sum on the three odd shifts would be 3·111, odd. But modulo 2 it is the sum on odd-index rows plus the sum on odd-index columns, both 3·111, hence even. This is a real 5-versus-6 modular distinction, not the source of those same numerals in the asymptotic.

## Central comparison with a positive fraction of cyclic diagonals

For these disjoint shift indicators the exact centered block is nI_k−J_k, so the full Gram determinant is n^(2n−4+k−1)(n−k). This calculation is for disjoint offsets and does not assign the usual two crossing diagonals their cyclic determinant. If k/n→ρ∈[0,1], k<n, the projection leverage of the shift block at a cell is 1/n−1/n² on a marked shift and 1/[n(n−k)]−1/n² on an unmarked one. Indeed the projected shift means are free on each marked group, constant on the unmarked group, and have grand mean zero. Add 2(n−1)/n² from the orthogonal row and column spaces. The normalized Gaussian on the coefficient space therefore has P₂/n→2+ρ and P₄→12+15ρ (sum three times the squared diagonal variances; Gaussian pairings and trace O(n) give variance O(1/n)). The extra weight on the unmarked group is O(1/n), and when ρ=1 it is confined to o(n²) cells, so the same limits apply at that endpoint.

Substitute these into the preprint's exact permutation fourth-cumulant coefficients divided by 24. The limiting quartic correction exponent is
```
−(12+15ρ)/20 − (2+ρ)²/10 = −1 − (23/20)ρ − ρ²/10.
```
This recovers −1 for any fixed bank of cyclic diagonals and gives −9/4 as almost every shift is read. It is a **Gaussian-saddle correction**, not a count asymptotic for a growing bank: the noncentral Fourier bounds must be checked for many transversals, and the exact lattice must be tested along the chosen subsequence. In particular no positive central-density proposal can override the order-6-type lattice veto above.

**Existence witness at five.** In indices i,j∈Z/n, let [·]_n be the representative in {0,...,n−1}. For gcd(n,6)=1 the board A_ij = 1+n[i+2j]_n+[i+3j]_n is normal and has all rows, columns and cyclic diagonals in both directions magic. The two digit maps together have determinant 1, so they enumerate the n² digit pairs exactly once. Their slopes on rows are 2,3; on columns 1,1; and on the two diagonal directions (3,4),(−1,−2), all units. Hence order 5 has a literal modular-table construction for all shifts, not just a passing lattice test. This standard affine construction does not explain the leading asymptotic.
