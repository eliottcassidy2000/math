# A common binary period already rules out nine repair bits

This extends the shared-column-subspace obstruction to arbitrary nonlinear column sets with a single common nonzero translation symmetry. Setting: the [Selfridge–Fermat CRT board](selfridge_fermat_crt_clock_exact_fault_budgets_20261215.md) has four K_(9,16) blocks with trusted marginals. A spanning tree per block separates tree cells from the 120 authoritative data cells. For one persistent raw-cell fault, following the systematic forest reconstruction and subtracting the predicted pools, the effective signature of an edge is the XOR of its endpoint potentials. A data signature must be nonzero and must not equal the signature of any other edge in any block. Tree–tree collisions between blocks are allowed. This is not a result for errors on returned XOR frames.

## Within a block all 144 signatures are distinct

Equal row or column potentials would force a complete two-row or two-column rectangle into the tree, since each colliding edge must be a tree edge. With distinct vertex potentials on each side, equal edge signatures can only occur on disjoint edges. The opposite two corners then also have equal signatures by the rectangle identity, so again the tree would contain a four-cycle. Thus there is no collision within any block.

## Even one shared translation costs at least 528 signatures

Let d≠0 be a binary direction under which every one of the four 16-element column sets is invariant. The column sets can otherwise be unrelated and need not be affine. In each block partition its columns into eight d-pairs. A row translates each pair to a coset mod ⟨d⟩ in signature space. There are 72 distinct such cosets in each block, by injectivity. When two blocks occupy the same coset, the corresponding two edges in *each* block must be tree cells. Each column pair in a given block can furnish at most one shared coset: two such occurrences would use the same two columns in two distinct rows, forcing a rectangle in the tree.

Writing I for the total number of shared coset incidences, I≤32. Each shared coset has at most four incidences, so the number of distinct occupied cosets is at least 288−I+I/4≥264. This means at least **528** distinct signatures. Nine bits give only 512. This covers parallel column subspaces as a special case, and also excludes nonparallel affine spaces with a nonzero common intersection of their directions. The count is sharp: with ten bits, use all 16 four-bit column words, use the zero row word in all four blocks, and assign the other 32 row words distinctly using a six-bit row register. Choose the whole common row as tree edges, plus the column-zero edge at each other row. All other edges are data. The union is 33 disjoint cosets of the common four-bit column subspace, exactly 528 distinct signatures.

## A near-period obstruction in nine bits

For any nonzero d, let t_i be the number of complete d-pairs contained in block i's column set, so 0≤t_i≤8. Put T=∑t_i and t_*=max t_i. The paired parts of the edge sets occupy at least 8T+t_* quotient cosets: start with 9T incidences and duplicate at most T−t_* of them. To see the latter, choose a block with t_* pairs and count one incidence per shared coset there if possible; any repeated incidence belongs to another block and uses one of that block's t_i allowed shared pairs.

If a block has u=16−2t_i unpaired columns and u≥1, the 9u edges through these columns can contain at most 9+u−1 tree edges. Thus at least 8(u−1) of them are data signatures and must lie outside all paired cosets. They cannot lie even in a paired coset of their own block because that would violate within-block injectivity. Data signatures are globally distinct. The resulting necessary inequality in nine bits is
```
2(256 − 8T − t_*) ≥ 8 ∑ max(0, 15 − 2t_i).
```
In particular T≤30 for every d. Among the sorted profiles with T≥30, the only one not eliminated is (7,7,8,8) at T=30, where equality is forced. If a nine-bit construction exists it must therefore break a shared direction in at least two of its four blocks when it is that close to periodic. This does not rule out all nine-bit labelings.

## What equality in the near-period test would force

For profile (7,7,8,8), exactly eight quotient cosets are unused by paired edges. Their sixteen labels are precisely the singleton data signatures of the two deficient blocks, with eight in each. In either deficient block all seven column pairs are used once in shared cosets (14 tree edges), and the other ten tree edges form a spanning tree on the nine rows and the two singleton columns. Therefore exactly one row has both of its singleton edges in the tree; each of the other eight rows has exactly one singleton tree edge and one singleton data edge.

Moreover every shared paired coset lies in **both** full-period blocks. Indeed in the duplicate bound one can choose either full-period block as the distinguished block. Equality would be lost if any duplicate coset omitted the distinguished block, or if any other block used fewer shared incidences than its pair capacity. Thus there are exactly eight shared paired cosets, covered by both full-period blocks, and each deficient block occupies seven of them. This fixes how the boundary case must use its singleton and paired cells, without deciding its feasibility.

## Ten-bit replay

```js
const used=new Map();
for(let b=0;b<4;b++)for(let i=0;i<9;i++)for(let j=0;j<16;j++){
 const sig=((i?8*b+i:0)<<4)^j, data=i>0&&j>0;
 if((data&&(!sig||used.has(sig)))||used.get(sig)===true)throw Error("collision");
 used.set(sig,(used.get(sig)??false)||data);
}
if(used.size!==528||[...used.values()].filter(Boolean).length!==480)throw Error("size");
```
