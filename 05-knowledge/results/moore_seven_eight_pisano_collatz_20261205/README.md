# The 7 and 8 clocks inside Moore adjacency, and Collatz phase loss

This continues the [corrected first twin gate](../four_nine_twin_gate_and_chanpak_square_flanks_20261205/README.md) and [the 5x/7x return rails](../signed_ap_collatz_11_pollock_pell_relays_20261205/README.md). Here 4 and 8 are the two even addresses flanking 6: 4 works with (3,5), 8 fails with (7,9). There are other nonsix even addresses later; 4 is the only true twin midpoint outside 6Z.

## 1. The two spectra literally contain 7 and −8

For a diameter-two Moore graph of degree d, with adjacency A and all-ones matrix J,
    A²+A=(d−1)I+J.
On the sum-zero lattice L the J term disappears. For d=57 the two roots are +7 and −8, with multiplicities 1729 and 1520, in addition to the regular eigenvalue 57. On a rational plane spanned by one eigenvector of each root, take the projective coordinate t=(positive-root coefficient)/(negative-root coefficient). A sends t to −7t/8; A² sends t to 49t/64. Reflection of the negative-root coordinate converts the one-step multiplier to +7/8.

This is exactly the centered return of the positive 7x+1 shortcut on its odd/even/even branch: x−1 goes to (7/8)(x−1) for x≡1 mod 8. Thus A² has the projective multiplier of two such returns. Multiplying A by 3 sends the eigenvalues to 21 and −24 without changing that rational projective dynamics.

But the sign reflection itself is a rational, not integral, operator on L. It is S=(2A+I)/15. At p=3 or 5, reduction of 2A+I cannot vanish on L mod p: if it killed all e_i−e_j, its columns would be equal, and symmetry would make it constant. Its off-diagonal entries include both 0 and 2, a contradiction. Therefore S does not preserve the integral lattice localized at either 3 or 5. The rational similarity cannot simply be used as an integral Collatz transition. The 7-adic residue coordinate and the actual 2-adic branch guard remain different structures.

## 2. A native context for the 7→21 versus 8→24 clocks

Define the adjacency group to be the finite cokernel of the integral adjacency matrix, not the graph's Laplacian critical group. For each prime dividing the determinant, precisely one rational eigenvalue is zero mod p in the integral-spectrum Moore examples. If it is r, separate its factor X−r from the other roots by the Bézout idempotent over Z_p. On that entire summand A acts as the scalar r; all other factors are units. This proves the full p-primary structure, even where the *other* roots collide. For degree two, the cyclic graph's adjacency relations are e_(i+2)=−e_i. On any odd cycle these leave exactly Z/2, detected by summing coordinates mod 2.

Run the Fibonacci matrix Q=[[1,1],[1,0]] on two copies of the adjacency group. On a group of exponent m its order is Π(m), since Q^t−I must have every entry divisible by m. CRT gives the following exact values.

| Graph | Adjacency cokernel | Exponent | Fibonacci order |
|---|---|---:|---:|
| Any odd cycle | Z/2 | 2 | 3 |
| Petersen | (Z/2)^4 ⊕ Z/3 | 6 | 24 |
| Hoffman–Singleton | (Z/2)^28 ⊕ (Z/3)^21 ⊕ Z/7 | 42 | 48 |
| Hypothetical degree 57 | (Z/8)^1520 ⊕ (Z/7)^1729 ⊕ Z/57 | 3192 | 144 |

So Hoffman–Singleton already realizes the 7→21 plateau on its odd primary part. The two degree-57 zero-sum eigenspace lattices individually have adjacency quotients of exponent 7 and 8. Scaling their adjacency by 3 changes those exponents to 21 and 24. The 7-rail absorbs the added 8-step mod-3 clock, while the 8-rail changes from 12 to 24. These lattices over Q are complementary, but they cannot be simply identified with an integral direct decomposition at 3 or 5, as the sign-reflection test shows.

For the whole hypothetical graph, multiplying all entries of A by 3^j multiplies each Smith invariant factor by 3^j. The exponent becomes 3192·3^j, and the global Fibonacci order is
    144·3^max(0,j−2).
Indeed the 19 factor already has period 18, while Π(3^k)=8·3^(k−1) by lifting Q⁸≡I mod 3 but not mod 9. The 7 rail supplies the factor 16, and the 8 rail supplies period 12. The first two scales of 3 are absorbed globally; the third gives order 432. This is a spectral checksum of any candidate, not a construction or obstruction to existence. The odd-cycle row also shows the loss: the clock does not distinguish the infinitely many cycle lengths. See [Hoffman–Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf); for the different [Laplacian critical group](https://www.sciencedirect.com/science/article/pii/S0012365X16303351), the answer is not this adjacency group.

## 3. What increasing the modulus does in guarded Collatz

For either sign use the shortcut x/2 if even and (3x±1)/2 otherwise. Fix a length-k parity word with s odd steps. Its affine slope is 3^s/2^k. The parity word is fixed by the input mod 2^k. Fix also an odd modulus m coprime to 3. Inputs
    x_j=x₀+2^k m j, j=0,…,3^e−1
have the same parity word and the same mod-m address, while exhausting the possible initial 3^e phases. Their k-th output differences from x₀ are exactly 3^s m j. Hence they leave 3^max(e−s,0) distinct output phases mod 3^e, each with 3^min(e,s) antecedents among these lifts. At mod m the branch action is a permutation once the word is chosen; at mod 3^e each odd step erases one base-three digit until all e are exhausted.

For the 7→21 rail, the separate parity guard matters: knowing only x mod 7 does not choose the Collatz word. Once chosen, the mod‑7 phase is reversible, while the new mod‑3 phase merges after the first odd step. For 8→24 take k=3 and m=1. In each of the eight parity words compare the three lifts x,x+8,x+16. The all-even word keeps all three mod‑3 outputs; each other word merges its three lifts by the third step. Thus the ×3 extension doubles a **reversible Fibonacci period** on that rail but usually adds only **transient Collatz state**. It is the same prime but not the same mechanism, and this finite-word calculation gives no convergence theorem.
