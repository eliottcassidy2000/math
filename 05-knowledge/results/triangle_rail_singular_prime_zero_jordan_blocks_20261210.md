# Singular zero cells give an explicit Jordan-block law

2026-12-10. **Proved.** Extends [Gauss's endpoint test](triangle_rail_prime_zero_site_slope_tanh_and_singular_cell_test_20261210.md) from geometric multiplicity to the full nilpotent Jordan type at the first digit.

Let p be an odd singular prime in that test, and reduce the value-grid operator J on Z/p^a modulo p, for a≥2. There are N=p^(a−1) zero sites and N open cells. Let r be the algebraic multiplicity of zero of the common Dirichlet cell matrix, and let η be Gauss's reflection sign: allowed boundary values satisfy v_(u+1)=−η v_u. Then the full zero Jordan type is:

- If η=+1, there are N blocks of size r+1.
- If η=−1, there are N−1 blocks of size r+1, one of size r, and one of size 1 (if r=1 this means two singleton blocks).

In particular, although every single cell has only **one eigenvector** at zero, the cell multiplicity r can exceed one. At p=7 it is two, so the first-digit nilpotent exponent is three, not two.

## Proof

The Dirichlet matrix is tridiagonal with every adjacent off-diagonal entry nonzero. Its first basis vector is cyclic by the successive nonzero subdiagonals. Therefore its zero primary part is a single Jordan chain of length r. The open-cell subspace of the full grid is invariant, and is the direct sum of N such cell representations. The quotient, the N boundary values, has zero operator. The invertible cell summands can be separated from the zero summand by the primary decomposition, leaving an extension of N length-r chains by an N-dimensional zero quotient.

Choose lifts of the boundary basis. By adding cell vectors to a lift we may remove the image of that lift along the image of the cell operator. Its only remaining obstruction is the image in the N-dimensional cell cokernel, i.e. in the top coordinates of the N Jordan chains. The rank of this obstruction map is N if η=+1, because the alternating boundary condition has no solution around the odd grid, and N−1 if η=−1, because the valid boundaries are exactly the constant lines. A simultaneous change of the N cell-chain bases and of the boundary basis reduces that map to a diagonal of ones and zeros. Each one extends one length-r chain by one vector; the unused chains stay of length r and each unused boundary vector becomes a singleton. This gives the claimed types.

## Small-prime checks

With rows of a cell numbered 1,…,p−1, the diagonal is i² and the product of the off-diagonal pair at i−1,i is −i(i−1). Thus its characteristic polynomial is given by
    D_0=1, D_1=X−1,
    D_i=(X−i²)D_(i−1)+i(i−1)D_(i−2)  (2≤i≤p−1).
Read r from the first nonzero coefficient of D_(p−1) modulo p. For p=3,7,23 the constant-through-first-nonzero coefficient lists are (0,1), (0,0,4), (0,1), respectively. Scanning primes below 2000 using the endpoint recurrence and this continuant gives the following singular cases:

| p | η | r |
|---:|:---:|---:|
| 3 | − | 1 |
| 7 | − | 2 |
| 23 | + | 1 |
| 151 | − | 1 |
| 307 | − | 1 |
| 569 | − | 1 |

Thus p=7 is the only case in this finite range with a length-three first-digit block. No density or global classification of singular primes is claimed.
