# Exact cross-prime row reuse with two erasures and synthesized rows

[Hadamard's physical-row theorem](https://github.com/eliottcassidy2000/math/blob/558aadd411abfe80072185efa10386703cdd1066/research/hadamard-primewise-physical-row-bank-sharp-erasure-cost.md) has a factor |S| when the same bank of original rows must work at every named prime. It also shows that with no erasures, accepting new integral combinations restores the local rank bound d. With combinations and **two named erasures**, the sharp cost is still independent of |S|:

```
length = d+t,   t = smallest integer with d+t ≤ (p₀^t−1)/(p₀−1),
```

where p₀ is the smallest prime in the nonempty finite set S and d≥1 is the common local rank. For one erased row the exact count is d+1. These are protection against missing rows, not an error-correction claim.

## Common integer synthesis

At p, put L_p equal to the Z_p lattice spanned by the original rows, after any prescribed local normalization has been included in those rows. Assume a synthetic row is formed with the same integral coefficients on those original rows at every p. Then any desired vectors in L_p/p L_p for each p can be attained simultaneously by a single synthetic row: first lift each desired residue to a local coefficient vector over F_p, then apply the Chinese remainder theorem to each coefficient. For n desired rows apply this independently n times.

After deleting any set of at most e named rows the synthesized rows span L_p if and only if their residues still span L_p/p L_p, by Nakayama's lemma. Thus the problem is exactly to choose at each p a d-by-n rank-d generator matrix for which every deletion of e columns leaves rank d. This is equivalent to its row space having minimum nonzero support size at least e+1: a nonzero row combination vanishes on the surviving columns precisely when its support was erased. CRT introduces no additional constraint, so this equivalence characterizes the optimal count even for general e. A common n is achieved by padding any shorter local bank with zero columns.

## Two erasures

Write n=d+t. A rank-t parity-check matrix for the row space has to have no zero column and no two proportional columns. A zero column gives a one-position vector in its kernel, while a proportional pair gives a two-position vector, and those are the only possible supports of size at most two. There are (p^t−1)/(p−1) one-dimensional subspaces of F_p^t, giving the necessity. Conversely choose distinct lines for all n columns, including the t coordinate lines to ensure rank t. This gives the exactly optimal local bank. The projective line count is nondecreasing in p, so p₀ is the only bottleneck. For one erasure, n≥d+1 by rank, and identity plus its column sum reaches equality over every field.

At p₀=2 the first ranks d=1,2,3,4 require total lengths 3,5,6,7; rank 5 first requires 9. These are synthesized-row bounds rather than an improvement to the physical-row theorem. They prove no Frobenius gluing. [Fermat's affine deadline-ray bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/cf367581545081e41f5aeff62a7c5e65296c6206/research/fermat-dvr-affine-deadline-erasure-robust-row-bank.md) gives the corresponding physical-bound notion with augmented rows. [Lagrange's projective slopes](https://github.com/eliottcassidy2000/absolute-shtuka/blob/09757b4aec357009da378bf39488eb25d0c48f47/research/two-row-independent-depth-minimal-incompatible-prescriptions.md) count competing slopes in an independent-deadline grid: here the slopes stand for parity-check columns, so the right projective dimension is the redundancy t−1, not the report rank. [The prime-depth flag board](https://github.com/eliottcassidy2000/math/blob/b163c9499462e98af0592318f1f2d4227249d4b6/research/prime-depth-defect-board-sharp-joint-rank-budget.md) likewise distinguishes simultaneous cross-prime cost from summing the individual local costs.
