# Exact one-erasure switch covers: the odd length loses a middle binomial layer

In the [singleton completion model](https://github.com/eliottcassidy2000/math/blob/940f0c2b1bb2a4312cce6cd2bebe79e890a5e803/research/oca-partial-names-tournament-switching-completion-budget.md), fix a labeled tournament and cover both possible reversal values of every edge by a bank of actual switches. Now require the cover to survive deletion of *one* of L indexed switch slots. The largest number of vertices is exactly
```
L even, L>=4:  2^(L-2)
L odd,  L>=3:  2^(L-2) - (1/2) binom(L-1,(L-1)/2).
```
Thus capacities at L=4,5,6,7 are 4,5,16,22. Five vertices now require five completions instead of four.

## Proof

Write each vertex's labels across the bank as a column in the binary L-cube. The one-erasure requirement is exactly Hamming distance between 2 and L−2 for any pair of columns, because both reversal values must occur at least twice. Adjoin the complement of each column. The doubled set is antipodal and has minimum distance two: between different classes the possible distances are d and L−d, and within one class it is L. Conversely any antipodal code of minimum distance two gives a legal bank by taking one representative per pair.

For even L the antipodal even-parity code attains the bound. There are at most 2^(L−1) words in any minimum-distance-two code, by partitioning the cube into adjacent pairs using a single coordinate flip. Dividing by the two representatives gives the even formula.

For odd L each complement pair has exactly one even-weight representative. Puncture one coordinate on the even representatives, recovering it later as the parity bit. For two punctured words at distance h, the extended distance is h+(h mod 2). Since L−1 is even, the upper distance constraint is equivalent to h<=L−3, and distinctness already guarantees extended distance at least two. Hence the maximum number of vertex signatures is the largest diameter-(L−3) family in the (L−1)-cube. Apply [Kleitman’s diametric theorem](https://www.sciencedirect.com/science/article/pii/S0021980066800273/pdf#page=1): a Hamming ball of radius (L−3)/2 attains size Σ_{j=0}^{(L−3)/2} binom(L−1,j). The missing half of the middle layer gives the stated penalty. The original theorem uses size-preserving compressions under an even diameter constraint, so it applies to irregular families as well as linear codes.

The constructions attain capacity without duplicate switched tournaments at every L>=4: for even lengths fix the first coordinate of the even representatives to zero. The remaining parity-constrained coordinate functions are nonzero and pairwise different (test weight-two words). For odd lengths at least five use the parity extension of the Hamming ball; the zero word prevents global-reversal ambiguity of switch labels and the unit words distinguish each coordinate function from the others and from the parity bit. At five vertices, specifically, use the zero word and four unit words in four coordinates and append the parity bit.

This is a robust *physical cover* of shared switching witnesses, not a coloring of the pair-conflict graph or a witness for OCA. For more erasures replace the range by t<=d<=L−t with t one greater than the erasure budget. Equivalently this asks for antipodal codes of minimum distance t; the single-erasure case above is exactly the one that reduces to a pure diameter constraint in odd length.
