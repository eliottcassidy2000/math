# Balanced valuation forests of rough cubic trades: five incompatible charts

2026-12-23. Exact arithmetic result; not Andrica itself.

Sources: Erdős' signed cofactor board (https://github.com/eliottcassidy2000/math/commit/a9040e6f6bbaecc82029be6134994ad713e702ee), Gauss' actual board (https://github.com/eliottcassidy2000/math/commit/5a73bf6448c9c2ba7834c23133c3e8a16a2dfd13), and Euler's Hall decomposition in the Andrica thread. Related general Haar-tree representation: https://arxiv.org/abs/2208.09927.

## Balanced bipartite valuation theorem (any m)

Let R_i,C_j be integer points, no cross equality, and let V_ij=v_l(R_i-C_j). Assume all row and column sums equal A. There exists a permutation of columns making V a symmetric positive semidefinite hierarchical block matrix, with diagonal entries maximal in their rows. In fact all positive-residual residue nodes contain equal numbers from each shore. No equality of raw residues beyond the terminal nodes is required.

Proof: start with all m points per shore and residual A. At depth t after subtracting shared-prefix contributions, within a node the remaining matrix has nonnegative entries and every row and column sums to the same residual B. When B>0, partition by next digit. Distinct children have zero residual cross entries. No child can contain just one shore: its positive-residual row or column would be zero. Within each child the sum of entries is both B times the row count and B times the column count, so the counts coincide. If a child has k pairs, subtract one from each k-by-k entry; the new row/column residual is B-k. Continue until zero (each nonempty child consumes at least one). Pair arbitrarily inside terminal nodes, but nowhere across a positive-residual split. Now V is the sum of the all-ones matrices on each nested block at each positive level. This proves symmetry, ultrametric inequality, PSD and the exact matching criterion. Conversely any matching respecting positive-level blocks works. Number of permissible matchings is the product of factorials of terminal block sizes. A matching satisfying symmetric ultrametric inequality and diagonal dominance necessarily respects every positive cross-depth block: a maximal row entry must be chosen as diagonal, so every row in such a block matches there.

The eigenvalues have a particularly simple recursive description: all-ones gives A. At any actual split, vectors constant on child blocks with weighted sum zero have eigenvalue given by the residual after subtracting all contributions common to that parent block. There are (#children-1) such dimensions. Terminal block zero contrasts have eigenvalue zero. Proof by block sums, since ancestor all-ones matrices annihilate each contrast and each child's remaining row sum is the common residual. Thus the entire spectrum is a collection of remaining comparison budgets; PSD is not an extra assumption.

## Three-pair specialization

After a pair matching and reordering the labels, every V has form
[
V=\begin{pmatrix}h+R&h&h\\h&h+b+s&h+b\\h&h+b&h+b+s\end{pmatrix},\quad A=3h+R,\quad R=2b+s,
]
with nonnegative integer h,b,s. This follows by removing the common minimum h and then splitting as 1+2 or 1+1+1 (b=0), or stopping (R=0). The three orthogonal eigenvectors are (1,1,1),(2,-1,-1),(0,1,-1), with eigenvalues A,R,s. Determinant ARs, rank exactly the number of positive budgets. For l=2 the first nontrivial split has at most two children, so b>0 when R>0. If the shores have equal sums and m=3 odd, the terminal all-constant case at the first split would put all three row residues in one child and all three column residues in the other (opposite next digit), contradicting equal sums modulo the next power of 2. Hence R>=2 and v2(Delta)>=5 as in Euler's separate argument.

For the rough K3,3 board assume q_ij are distinct odd primes, all six products distinct, equal additive sums and total products, and the quotients d_ij=(R_i-C_j)/q_ij are nonzero and prime-factor-disjoint from the q bank (as ensured by |d_ij| below the roughness cutoff in the cited theorem). Then their common signed row/column product is Delta. For each l|Delta the valuations of d coincide with V above. The local cut spectral result applies. It is not legitimate to use one matching at all primes without checking.

## Exact five-chart obstruction in Gauss' concrete board

The signed quotient matrix is
```
-63624 -161304 -13500
 25380  -72300  75504
 85800  -11880 135924
```
and |Delta|=138547876896000=2^8*3^5*5^3*11^2*13*47*241. For each l, admissible column permutation (one-line notation, 1-based):
- 2: 132 or 231 (eigenvalues 8,2,0)
- 3: 312 (5,2,2)
- 5: 321 (3,3,1)
- 11: 132 or 231 (2,2,0)
- 13: 231 (1,1,1)
- 47: 213 (1,1,1)
- 241: 123 (1,1,1).

Five of six charts are forced by singleton matchings at 3,5,13,47,241. They cover 2 and 11 as well. Consequently minimum common chart bank size is exactly FIVE; no single matched comparison chart, even at the valuation level, works at every prime. This is an actual local-to-global chart obstruction, not a statement about prime adjacency or proof of Andrica. It suggests retaining local permutation holonomy rather than averaging cofactor valuations.

Replay (Python):
```python
from itertools import permutations
from math import prod
D=[[-63624,-161304,-13500],[25380,-72300,75504],[85800,-11880,135924]]
def v(x,p):
    e=0
    while x%p==0: x//=p;e+=1
    return e
for p in (2,3,5,11,13,47,241):
    A=[[v(x,p) for x in row] for row in D]
    good=[]
    for perm in permutations(range(3)):
        B=[[row[j] for j in perm] for row in A]
        if all(B[i][j]==B[j][i] and B[i][j]<=B[i][i] and all(B[i][j]>=min(B[i][k],B[k][j]) for k in range(3)) for i in range(3) for j in range(3)):
            good.append(''.join(str(j+1) for j in perm))
    print(p,good)
```

Archive dictionary: [wild three-center Smith](https://github.com/eliottcassidy2000/math/blob/main/research/witt-wild-three-center-midpoint-smith-profile.md) (separate local precision budgets); [primitive remainder Smith rank](https://github.com/eliottcassidy2000/math/blob/main/research/absolute-shtuka-primitive-remainder-reduces-smith-rank.md) (rank loss after compression); [centered splice Ferrers overlap](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/centered-splice-with-ferrers-table-overlap.md) (named cut alignment). The five-vs-six result is an exact example of adaptive perspective, not a universal five-platonic analogy.
