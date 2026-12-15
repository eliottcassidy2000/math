# Triple-intersection obstruction to nine-bit raw-cell repair

## Model

Take four copies of the complete bipartite graph K_(9,16), each with a designated spanning tree. A raw-cell signature in a binary linear repair is the sum of its two endpoint potentials in V=F_2^b. Signatures of all off-tree edges must be nonzero, distinct, and different from every tree-edge signature. Tree-tree collisions may occur. This is the raw-cell model, not errors in returned pooled frames: the off-tree values are read systematically and trusted row and column marginals determine the remaining forest once those values are known. Subtracting the pool values predicted from the returned systematic values gives each forest edge its column of the repair matrix; an off-tree fault gives the sum of those columns on its tree path. Integrating the columns along each tree produces the endpoint potentials. Conversely any potentials give such columns by restriction to forest edges.

**Result.** Suppose each column-potential set is an affine four-space a_i+U_i in V. Call block i protected if U_i∩U_j∩U_k is nonzero for every j,k different from i (j=k is allowed). If at least two blocks are protected, nine bits cannot work. In particular this excludes four distinct column directions with all triple intersections nonzero, even when the common fourfold intersection vanishes. Without any affinity assumption, nine bits also fail if the four column sets have a common nonzero translation period.

## Counting shared cells

Inside a single block every edge signature is distinct. Two identical row potentials would collide on all edges of K_(2,16), forcing a cycle into the tree. Identical column potentials are excluded by K_(9,2). A collision on disjoint edges would also occur between the opposite two corners of their rectangle, so all four corners would have to be tree edges. Consequently the signature set S_i of each block has size 144; its nine rows give a disjoint decomposition.

Call a cell shared if its signature belongs to at least one other block. Shared cells are tree edges. Write s_i for their number in block i, so s_i≤24. For any designated block h,
 
    |union_i S_i| ≥ 576 − sum_(i≠h) s_i.

Indeed, put S_h first, then at most s_i signatures fail to be new on adding S_i. This bound does not assume that a shared signature belongs to just two blocks.

Now fix an affine block i and two different rows of i. In the column coordinates B_i=a_i+U_i of that block, where a row is translated by its row potential, the shared columns of one row are a union of affine cosets of U_i∩U_j over all rows of all other blocks j. This follows by intersecting two translated affine spaces and pulling back by the row translation of i. If the columns shared in the two rows overlap in two or more column coordinates, the shared cells contain a rectangle, impossible. But a constituent affine intersection from one row and a constituent from the other are either disjoint or meet in a coset of U_i∩U_j∩U_k. For protected i a nonempty meeting always contains at least two coordinates. Hence the shared-column sets in distinct rows are disjoint, so s_i≤16.

With two protected blocks, choose h to leave both among the other three. The union then has size at least 576−16−16−24=520>512. With three or four protected blocks one can leave three protected blocks besides h, and the union has size at least 528. For a concrete direction template missed by a common-period test, use independent e_1,...,e_4,f_1,...,f_4 and choose U_i=span({e_j:j≠i},f_i). Every triple intersects in a line, but the fourfold intersection is zero. Pairwise intersections need only have dimension two.

For arbitrary 16-element column sets, if a fixed nonzero w is a translation period for all four, the set of shared columns in every row is w-invariant: two rows that meet at one signature also meet after translation by w. Thus any overlap in column coordinates between two rows forces a rectangle again, giving s_i≤16 in all four blocks, with no affine hypothesis.

## Benchmark and scope

Ten bits suffice, including without column restrictions: use a two-bit block, a four-bit row address chosen from nine distinct nonzero values, and a four-bit column address. Assign the tag and row address to the row potential and the column address to the column potential. All 576 edge signatures are nonzero and distinct. Thus ten is exact for the protected classes above. The proof leaves open nine bits with more transverse affine directions, or with aperiodic nonaffine column sets. It neither assumes that forest-forest collisions can be forbidden globally nor asserts that late integer Gilbreath rows are determined by their binary signatures.

The relevant structural distinction is the same as in the [marked binary matrix atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md): a common column coordinate is a mark. Here marks pulled back from separate intersections are incompatible precisely when they produce a four-cycle in the repair forest.

## Reduction when exactly one column pair is transverse

Suppose a nine-bit solution has exactly one pair, A,B, with U_A∩U_B=0. Then their shared signature count is **23**, and in the remaining one-bit quotient V/(U_A+U_B) the two row counts must split as **8+1 and 2+7**, with 8 aligned to 2. After naming A the 8+1 block, there is a specific direction d≠0 in U_A (the difference between the two compatible B row cosets inside U_A) such that both other blocks C,D satisfy

    U_A∩U_C = U_A∩U_D = <d>.

In particular the remaining directions cannot have arbitrary nonzero pairwise intersections.

Proof. All 96 tree edges have at most 32 distinct signatures, as the 480 off-tree signatures are globally distinct and private. Let P be the sum of the six pairwise signature overlaps. A tree signature present k times contributes binom(k,2) to P; counting incidences and using convexity gives P≥96, with equality only when 32 signatures each occur in three blocks. Every nontransverse pair has overlap at most 16, and that overlap is even, by its common nonzero period and the rectangle argument (applied to just that pair).

In the quotient by U_A+U_B, two rows in opposite quotient classes cannot meet, and two rows in the same class meet in exactly one signature. If a compatible class has r and s rows, the rs common cells must be acyclic in both blocks. With at most 16 columns in either block, this gives rs≤min(r,s)+15 when r,s>0. The pair total is also at most 24. The only possible totals left by these necessary conditions are 0, 9, 16 and 23, as verified by:
```python
pairs = {}
for r in range(10):
    for s in range(10):
        parts = [(r,s),(9-r,9-s)]
        if all(not a*b or a*b <= min(a,b)+15 for a,b in parts):
            count = sum(a*b for a,b in parts)
            if count <= 24:
                pairs.setdefault(count, []).append((r,s))
assert set(pairs) == {0,9,16,23}
assert pairs[23] == [(1,7),(2,8),(7,1),(8,2)]
```
If the total were 16 then all six pairs would have to attain 16 and P=96. In C every column would see exactly one incidence against each of the three other blocks: a shared period prohibits two distinct rows sharing that column against the same block, and each pair attains 16. But each contributing cell sees exactly two other blocks when P=96, so three incidences is impossible. Thus the transverse total is 23, and each nontransverse pair must hit at least 10 (it is even and otherwise the total is below 96).

In each of the eight A rows with two B collisions, the two column coordinates differ by the same d. To see this, write V=U_A⊕U_B⊕F_2 and choose column coset origins as part of the row translations; at fixed quotient bit a B row is marked by its U_A coordinate. Pulling back to the A column coordinates subtracts the same A row translation at both collisions. A has at most one more shared cell beyond its 23 with B. If a direction w≠0,d is a common period of A and C, the A/C overlap in each A row is w-invariant. In any of the eight small rows it contributes nothing unless the spare cell is there, in which case it contributes at most two. The ninth row contributes at most six in that case or at most eight if the spare cell is there. In either case A/C has overlap at most eight, contradicting the lower bound of ten. Apply the same reasoning to D. This is a necessary test for exactly one transverse pair; it does not decide that case nor treat all possible transverse-pair graphs.
