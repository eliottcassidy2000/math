# Exact rank-conditioned census of the dyadic ambiguity

[The unconditioned census](https://github.com/eliottcassidy2000/math/commit/b745dc3efc138364ade0ca070458831efc2379e6) counts all symmetric coordinates by commuting subfield. [Prescribed anchor rank](https://github.com/eliottcassidy2000/math/commit/e67b23cc955aa4d8769a9a5daeb5e32b3566d8e9) shows which stabilizers can occur at a given rank. Here is the full count conditional on rank, hence the chance that a constrained-rank mark repairs the last digit.

For rank-g carrier and binary symmetric coordinate of rank r, the number of matrices commuting with the prescribed subfield 𝔽_(2^d), d|g, is zero unless d|r. Otherwise set q=2^d, n=g/d, j=r/d. The count is
```
C_d(g,r) = [n choose j]_q · I_j(q),
I_0=1, I_1=q−1,
I_j=q^(j−1)(q−1)( I_(j−1)+[j−1 choose 1]_q I_(j−2) ).
```
The exact number with stabilizer degree d, for d|g, is Σ_(d|e|g) μ(e/d) C_e(g,r); their individual ambiguity fibers have size 2^(g−d). For rank r=0 use d|0 for every divisor, as expected. The same formula applies to a constrained-rank extra mark rather than a target. For a tuple with specified ranks r_i, replace C_e(g,r) in the inversion by ∏ C_e(g,r_i), since the matrices are chosen independently before taking the common stabilizer.

## Counting

An E-linear binary self-adjoint map, with E=𝔽_(2^d), is self-adjoint for the trace pairing valued in E. Indeed its two putative adjoint expressions have equal binary traces even after multiplying either argument by any a∈E, and the E/𝔽₂ trace is a perfect pairing. Via the nondegenerate symmetric relative trace form, E-linear self-adjoint maps correspond bijectively, rank for rank, to symmetric E-bilinear forms: take (x,y)↦B_E(Mx,y). Rank j forms are counted by choosing their (n−j)-dimensional radical and then an invertible symmetric form on the quotient. This gives the Gaussian coefficient times I_j. For I_j, border a symmetric (j−1)-by-(j−1) block. At corank zero the last scalar must avoid a single value of its Schur complement, leaving q^(j−1)(q−1) choices. At corank one, the last column must be nonzero on its radical, leaving q^(j−2)(q−1) possibilities for the column and q for the last scalar. Corank two or more cannot be repaired by one border. The number of corank-one blocks is [j−1 choose 1]_q I_(j−2), proving the recurrence. Inversion now uses the divisor lattice of F, because the exact commuting subfield is unique.

## Rank four check

The counts by possible fiber size, conditional on binary rank, are:

| binary rank | size 1 | size 4 | size 8 |
|--:|--:|--:|--:|
| 0 | 1 | 0 | 0 |
| 1 | 0 | 0 | 15 |
| 2 | 0 | 15 | 125 |
| 3 | 0 | 0 | 420 |
| 4 | 15 | 33 | 400 |

Summing recovers the unconditioned 16 / 48 / 960 split. Thus a uniformly random rank-two mark leaves a nontrivial degree-two stabilizer in exactly 15/140=3/28 of cases, while any rank-three mark removes the ambiguity. This is a census inside the linked dyadic experiment, not a distribution assertion about actual Tate periods.
