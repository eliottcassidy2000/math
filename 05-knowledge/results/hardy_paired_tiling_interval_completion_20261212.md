# Two tournament tilings: a sharp interval test for invertibility

**Proved.** Let a fixed directed Hamilton spine be 0 → 1 → … → m, on N=m+1 vertices. A chord (i,j+1), 0≤i<j<m, is a free bit. The first tiling sets B[i,j], the second B[j,i], and the seam prescribes B[i,i] (zero unless otherwise specified). Thus all m(m−1) off-diagonal bits are independent. This is the independent board in the [paired-tiling chart](hardy_paired_tiling_rank_probes_20261210.md), not the literal shifted minor of one tournament.

## Completion theorem

Fix the first tiling and a zero seam. The maximum rank over second tilings, over **any** field, is either m or m−1. It is m exactly when the closed intervals [i,j] from the 1-entries of the first tiling cover every integer 0,…,m−1. In terms of the original chords (i,j+1), each spine edge must be spanned by at least one forward chord. For an arbitrary prescribed diagonal, simply add singleton [i,i] for each nonzero diagonal bit.

To prove it, number columns from zero and let E_k be the span of the first k coordinate vectors. Write a_i for row i with its free lower entries set to zero. Its set A_i of possible rows is a_i plus all binary vectors in E_i. For any nonempty subset J of rows with maximal index k, the span of their sets is precisely E_k + span{a_i : i∈J}: taking differences in A_k gives every basis vector of E_k, and setting all free entries to zero gives each a_i. The span has dimension at least k. Hence the only subsets that could fail the linear Hall condition dim span(∪ A_i)≥|J| are full prefixes J={0,…,k}. For such a prefix the condition is exactly that some fixed entry in rows ≤k and columns ≥k be nonzero. This says that k is covered. By [Rado's independent-transversal theorem](https://doi.org/10.1093/qmath/os-13.1.83) these conditions are sufficient as well as necessary even when the free choices are *binary* over a larger field. Excluding row zero leaves a family all of whose subsets have |J|≤k; therefore rank ≥m−1 is always possible. In the uncovered case the first k+1 rows lie in E_k for any lower tiling, giving the matching upper bound.

This turns a determinant question over an entire second-tiling fiber into a single scan of the first tiling. It is an existence test, not a guarantee about any particular second tiling.

## What forgets the seam, and what does not

Over F₂ the coefficient of x^(m−r) in det(xI+B) is the parity of the collections of vertex-disjoint cycles covering r *seam positions*, with arcs read on the combined board. This is the permutation expansion with uncovered positions contributing x. In particular, det(B) is cycle-cover parity. The cycles need not be cycles of either original tournament. A common permutation similarity of the board preserves these parities; independent isomorphism of the endpoint tournaments does not.

The smallest zero-seam counterexample is N=4. In chord order (0,2),(0,3),(1,3), the upper bit list is (1,0,1) in both boards, and the lower lists are (0,1,0) and (1,0,0). The corresponding second tournaments are isomorphic: the map (0,1,2,3) → (0,3,1,2) sends the latter to the former. Their chord weights are both one. Yet
```
B = 0 1 0       C = 0 1 0
    0 0 1           1 0 1
    1 0 0           0 0 0
```
have determinants 1 and 0 over F₂. The first gives a directed seam 3-cycle; the second leaves an empty row. For N≤2 the board is trivial, and for N=3 each marked tiling has just one chord bit, which distinguishes the transitive triangle from the directed triangle even up to converse. Thus the counterexample is minimal. The isomorphism permutes the spine in the second endpoint, not the seam simultaneously, which is exactly the lost data.

## Replay

Enumerating the lower and upper bit masks for m=1,…,5 checks 1,052,741 boards over F₂. The numbers of first tilings with an invertible completion are 0, 1, 5, 50, 903. A direct replay (Python 3):
```python
from itertools import combinations
for m in range(1, 6):
    edges = list(combinations(range(m), 2))
    n = 1 << len(edges)
    def rows(u, v):
        a = [0]*m
        for k, (i, j) in enumerate(edges):
            a[i] |= ((u>>k)&1)<<j
            a[j] |= ((v>>k)&1)<<i
        return a
    def full(a):
        pivots = {}
        for row in a:
            while row and row.bit_length() in pivots:
                row ^= pivots[row.bit_length()]
            if not row:
                return False
            pivots[row.bit_length()] = row
        return True
    count = 0
    for u in range(n):
        covered = all(any(u>>k&1 and i<=t<=j
                          for k, (i,j) in enumerate(edges))
                      for t in range(m))
        seen = sum(full(rows(u, v)) for v in range(n)) > 0
        assert seen == covered
        count += seen
    print(m, count)
```
Next dictionary test: quantify the possible ranks over *both* Hamilton-spine choices of a fixed unmarked pair, rather than treating rank in one chart as a metagraph invariant.
