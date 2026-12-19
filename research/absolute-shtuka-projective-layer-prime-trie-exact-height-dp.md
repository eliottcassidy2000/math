# Exact one-prime height on a marked residue tree

The [odd-cycle example](./absolute-shtuka-fractional-layer-odd-cycle-height-optimizer.md) shows that perfect matching alone cannot optimize a one-prime layer price. Here is a complete one-prime optimizer for the two-added-column board with equal coordinate masses. It uses only counts of unmatched marked ends across each nested residue class, not arbitrary edge searches. It is not a construction of the common law across different primes.

## Ordered layers and two implementations

Keep the original board [I | 1 | y] with distinct y_i and n coordinates, with the missing pair layer law satisfying Σ_(j≠i) p_ij=2/n. Its mean q-adic defect is Σ_(i<j) p_ij v_q(y_i−y_j). A derangement π defines an admissible law by assigning probability (1/n)(1_(π(i)=j)+1_(π(j)=i)) to the pair ij. Conversely the symmetric matrix with off-diagonal entries (n/2)p_ij is doubly stochastic with zero diagonal, and decomposes into permutation matrices supported there. Hence the maximum is 1/n times the best total directed weight over derangements. This also explains the two-cycle and odd-cycle extreme components after symmetrizing.

For ordinary perfect-matchings when n is even the answer is the simpler formula
```
(2/n) Σ_(k≥1) Σ_(C mod q^k) floor(|C|/2).
```
At level k no more than floor(|C|/2) pairs fit in C. The bounds can be achieved simultaneously: recurse upward, pairing available unmatched representatives from different children until at most one is left in the class, then continue at the parent. Each of those pairs has valuation equal to the depth at which its vertices first meet. If n is odd the same procedure gives the largest total weight among near-perfect matchings with one free vertex, not a feasible layer law by itself.

## Exact fractional recursion

Build the trie of congruence classes of the y_i modulo q^k. A node C sits at depth d; distinct children split mod q^(d+1). Stop at singleton leaves. For each node define F_C(r) as the maximum directed weight of internal assignments with exactly r unused input vertices and r unused output vertices. The two sets of unused vertices need not coincide. The leaf state is F_leaf(1)=0 and all other leaf states impossible.

Choose legal child states r_1,…,r_m, set S=Σ r_i and B=max r_i. Then the transition is
```
F_C(r) = max [ Σ_i F_child_i(r_i) + d(S−r) ],
         over choices with max(0, 2B−S) ≤ r ≤ S.
```
Indeed there are S open ends on each side, in groups of equal size on both sides. Connect inputs to outputs from *different* children. The number of such links can be any integer from zero up to min(S, 2(S−B)). To see the upper bound on maximum size and its attainment, apply Hall deficiency to the complete off-block bipartite graph. A left set meeting two child groups sees all S right vertices; a set contained in child i sees S−r_i. Thus maximal deficiency is max(0,2B−S), and deleting links from a maximal matching realizes every smaller size. The endpoints themselves are irrelevant to feasibility once their child and direction are stored. Every link across children contributes exactly d. Taking F_root(0)/n gives the exact fractional optimum. Degrees with only one child simply transport r unchanged and incur no new charge in this recurrence.

## Example and limitation

For q=2 and y=(1,5,11,17,4,6), the maxima of the numbers of internal directed links at depths 1, 2, 3, 4 are respectively 6,3,2,2. At depth 2 the only nonsingleton is {1,5,17}; retaining three links forces a 3-cycle there. At depths 3 and 4 the only nonsingleton is {1,17}; retaining two links forces a 2-cycle there. These maxima cannot hold together. If depth 2 retains three links, the total over the four depths is at most 6+3+1+1=11. Otherwise it is at most 6+2+2+2=12, attained by the three two-cycles (1,17),(5,11),(4,6). Thus the exact optimum is 12/6=2, strictly less than the separately optimal layer sum 13/6. Even in one prime, levels of the residue hierarchy cannot be priced independently. The missing record is a boundary count of open ends at each node, not just the separate scalar valuation maxima.
