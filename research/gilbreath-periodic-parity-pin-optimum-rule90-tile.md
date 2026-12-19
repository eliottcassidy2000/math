# Exact optimum for periodic parity pins in a dyadic Rule 90 tile

This is a combinatorial optimization of the determined-cell rule used in [the anchored 4,000-append half-read certificate](https://github.com/eliottcassidy2000/math/blob/a34b496e7ecff8d8b51f3bc11585d45da00ae60a/research/hardy-gilbreath-periodic-parity-erasures-half-reads-4000.md). It optimizes the number of determined interior parities, not the actual integer cooling time.

Let q be a power of two and let S be the read residues in Z/q, with |S|=s and all unread launch bits independent. In a full q-by-q depth–column tile beyond the first q columns, a cell (j,t) is determined iff j−r belongs to S for every bit-submask r of t, computed modulo q. The parity coefficients are Pascal coefficients modulo two. Any residue which occurs among the submasks of the full depth already has its smallest representative as a submask, and that representative is a legal delay once j≥q. A known old-edge forcing term affects values, not which cells are determined.

Write K_q(S) for the number of determined cells in that tile. Then
```
max_{|S|=s} K_q(S) = F(s) = sum_{0≤i<s} 3^popcount(i).
```
One optimizer is the first s residues in bit-reversed order. At s=3 the optimum is 7, not 9; at s=5 it is 19, not 25. When s is a power of two, K_q(S) achieves s² exactly on the residue cosets of size s. In particular half and quarter reads can pin at most a quarter and a sixteenth of the interior cells respectively, independently of the old word.

## Fold

Split S into A and B on the half-sized cycle: 2u∈S iff u∈A and 2u+1∈S iff u∈B. At even depths the low delay bit is zero. At odd depths both its choices occur: odd columns require the same u in both halves, while even columns require the odd half shifted by one. Thus exactly
```
K_q(S)=K_(q/2)(A)+K_(q/2)(B)+K_(q/2)(A∩B)+K_(q/2)(A∩(B+1)).
```
Let a≥b be the sizes in descending order. Induction bounds this by F(a)+3F(b)≤F(a+b); the last inequality is proved below. To attain it, recursively fill one residue half completely before starting on the other, and use the same order inside each half. If S occupies only one half, its count just reduces to that of the half. If the first half is full of P=q/2 residues, both intersections have the same count as the partial half (translation does not affect K), so the count is F(P)+3F(s−P)=F(s). This is precisely bit reversal.

## Digital inequality

On a dyadic period P, weight j by 3^popcount(j). Among cyclic intervals of any fixed length inside this period, the prefix minimizes weight and the suffix maximizes it. Induct on P: any interval of length ≤P/2 projects to an interval in the lower half, with weights between the original projected weights and three times those weights. Both bounds are realized by the prefix and suffix, respectively. For longer intervals take complements. The unit period starts the induction.

For a≥b≥0, induct on a+b to show F(a+b)≥F(a)+3F(b). If b=0 this is equality. Otherwise write a=P+x, 0≤x<P, for the largest dyadic P≤a. If b≥P, set b=P+y, y≤x; using the dyadic recurrences reduces the claim to F(x+y)≥F(x)+3F(y). If b<P and x+b≤P, the claim reduces to F(x+b)−F(x)≥F(b), the prefix-minimum interval property. If b<P and x+b>P, write k=x+b−P. The claim reduces to F(P)−F(x)≥F(b)−F(k); the two intervals have the same length and the left one is the suffix ending at P. This exhausts the cases.

## Equality in the square bound

The map (j,t)↦(j,j−t) injects all known cells into S×S, because both endpoint delays 0 and t are submasks. Equality therefore forces every pair of read residues to contain every intermediate submask translate. If |S|>1, let r be the least 2-adic valuation of a nonzero difference between two of its members. All members coincide mod 2^r and both subclasses mod 2^(r+1) occur. For each j choose i in the opposite subclass. Then 2^r is a submask of j−i mod q, so j−2^r is also in S. Invariance under this translation gives the entire coset modulo 2^r. Conversely in a coset, all submasks of a difference divisible by 2^r are divisible by 2^r, so every endpoint pair is known. Singleton masks and the empty mask are immediate.

Verified every read mask at periods 1,2,4,8,16 (65,814 cases), including all cardinalities and the fold optimum. The proof does not assert fewer reads suffice for the anchored 4,000 appends: a cooling test may care about where the determined cells occur rather than their tile count.
