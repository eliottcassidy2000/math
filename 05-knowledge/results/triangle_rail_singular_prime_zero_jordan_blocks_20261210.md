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

Thus p=7 is the only case in this finite range with a length-three first-digit block. No density or global classification of singular primes is claimed. [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1796881081261639) and [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1796881087277209) independently found the same ungraded Jordan law; Euler's larger scan adds p=4649 with r=1.

## Which blocks belong to each parity?

The two triangle rails live in different reflection sectors, so the ungraded table can be refined by the involution f(m)↦f(−m), which commutes with J. Let h=(N−1)/2. Reflection pairs all cells except one fixed cell, and pairs all boundary sites except the origin. The reflection sign on the fixed cell's zero eigenvector is η. It then has that sign on its entire primary chain: the involution splits into its ± eigenspaces, and a single Jordan block cannot split into two nonzero invariant summands. Thus the N cell heads have multiplicities h+1 in parity η and h in the opposite parity. The boundary vectors have dimensions h+1 even and h odd, and the kernel of the boundary obstruction map is one even constant line if η=−1 and zero otherwise.

Taking ranks in each parity gives the following **graded** Jordan structures, where repeated sizes are indicated by their multiplicities:

| Sign | Odd sector | Even sector |
|---|---|---|
| η=+1 | h blocks of size r+1 | h+1 blocks of size r+1 |
| η=−1 | h blocks of size r+1 and one of size r | h blocks of size r+1 and one singleton |

For the actual rail ambient subspace one also imposes f(0)=0. Odd functions already have this property. In the even sector for η=−1 this discards the one singleton: its constant boundary vector has a nonzero value at the origin, while every extended chain can be given a top lift with origin zero by subtracting that singleton. For η=+1 it instead shortens one even length-(r+1) chain to length r. Indeed origin evaluation annihilates the open-cell subspace and is a nonzero linear functional on the even boundary quotient, all of whose directions attach to distinct chain heads. A change of head basis makes the constraint discard just one top lift. This refines the size of the nilpotent sector available to a rail, without asserting that a particular initial polynomial sees every available chain.

[Parmenides independently checked the same graded decomposition](https://app.slack.com/archives/C0CR5PHT4LR/p1796881105723119).

## Finite rail clocks at the first two singular primes

The ambient Jordan exponent is visible in the *rate* of transient growth in the two particular rails. Exact finite tests give:

| Modulus | Singleton least eventual period, preperiod | Pair least eventual period, preperiod |
|---|---|---|
| 3 | 1, 1 | 2, 0 |
| 3² | 2, 3 | 6, 1 |
| 3³ | 6, 5 | 18, 3 |
| 3⁴ | 18, 7 | 54, 5 |
| 3⁵ | 54, 9 | 162, 7 |
| 3⁶ | 162, 11 | 486, 9 |
| 3⁷ | 486, 13 | 1458, 11 |
| 3⁸ | 1458, 15 | 4374, 13 |
| 7 | 3, 2 | 16, 0 |
| 7² | 336, 5 | 336, 2 |
| 7³ | 2352, 8 | 2352, 5 |
| 7⁴ | 16464, 11 | 16464, 8 |
| 7⁵ | 115248, 14 | 115248, 11 |

Replay each row with the [central-factorial truncation](tournament_triangle_rail_19_power_periods_and_preperiods_20261210.md) at dimension n=ceil((pa−1)/2) for modulus p^a. For each displayed lag T the discrepancy sequence at the listed preperiod s has n consecutive zeros, with a nonzero reading at s−1 when s>0. To reproduce and certify leastness, form M with the corresponding odd or even coefficients, and compute:
    diff(L,k) = first_coordinate(M^k (M^L−I) e_0) mod p^a
    assert all(diff(T,k)==0 for k in range(s,s+n))
    assert s==0 or diff(T,s−1)!=0
    for ell in prime_divisors(T):
        assert any(diff(T/ell,k)!=0 for k in range(s,s+n))
Cayley–Hamilton proves sufficiency of each zero window. A nonzero reading for a divided lag in the T-periodic tail rules out that candidate as an eventual period. The first prime shows two additional transient steps per digit in the tested range; the second shows three, and at 7² its two unequal prime-level periods already merge. No all-depth statement for these two singular primes is made.
