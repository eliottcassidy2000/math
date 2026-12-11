# The exact operator-norm optimum of the singular Singer repair

Continue [the twelve-pin spanning-tree criterion](binary_singer_kernel_optimal_pin_geometry_20261211.md). For the \(Q=16\) singular norm graph, the smallest squared Euclidean reconstruction operator norm from twelve exact labeled coordinate reads is
\[
 13(8+\sqrt{43}).
\]
There are exactly \(630\cdot 13^{12}\) optimal labeled choices. All come from the same unlabeled tree. This is stronger than minimizing the worst individual pin column, which has other minimizers.

Let \(T\) be the complementary spanning tree in \(K_{3,7}\), and give each tree edge its orientation from the side of size three. For each nontree edge, its tree path has a signed incidence vector \(c_e\) in nine tree-edge coordinates. Reconstruction from the twelve pins has matrix \([I;C]\) on a single tile, up to signs, with the \(c_e\) as columns of \(C\). Its squared norm is the largest eigenvalue of \(M=I_9+CC^\top\), scaled by 13 for the repetitions of the tile. Give a signed tree coordinate \(x\) to each tree edge. Then
\[
 x^\top(M-15I)x = \sum_{e\notin T}(c_e^\top x)^2-14\|x\|^2 .
\]
We separate the optimum from every other tree at the rational number 15.

## Classify the tree shapes

The seven-side degree excess is two. Either one vertex on that side has degree three and the others are leaves, or two have degree two and the others are leaves. In the first case there is a central star on the three vertices of the other side, with six further leaves allotted in counts \((a,b,c)\). In the second there is a path with those three vertices alternating with two connector vertices, with five more leaves attached in counts \((a,b,c)\) along the path. Acyclicity and connectivity give precisely these shapes.

In the path case put weights \((1,-1,1,-1)\) on the four core edges in order, and zero on leaf edges. These are the additive potential differences of consecutive core heights \(0,1,2,3,4\). The missing two core edges contribute \(18\) to the sum of squared differences. A leaf at an endpoint of the path contributes \(20\) from its two missing edges, and a leaf at the middle contributes \(8\). Therefore \(x^\top(M-15I)x=62-12b\ge2\). Every path tree has squared norm per tile strictly bigger than 15.

In the star case order the three core edges by group and then order the six leaf edges by group. For the six unbalanced partitions of 6, the following integer witnesses show \(M\not\le15I\); coordinates not shown are zero.

```text
0,0,6  1,1,-2,0,0,0,0,0,0   24
0,1,5  1,1,-2,0,0,0,0,0,0   15
0,2,4  0,1,-1,0,0,0,0,0,0   2
0,3,3  0,1,-1,0,0,0,0,0,0   2
1,1,4  1,1,-2,0,0,0,0,0,0   6
1,2,3  1,2,-3,0,0,0,1,1,1   14
```

For replay, for a leaf \(f\) at group \(j\) and a missing incident edge from group \(i\ne j\), its tree-path vector is \(e_i-e_j+f\), where \(e_i\) are the core coordinate vectors. Summing its squared read gives exactly the displayed rightmost column.

## Balanced tree

Now each group has two leaves. Differences between the two leaves in each group have eigenvalue 3. On the three core coordinates and the three normalized group-mean coordinates the blocks of \(M\) are \(13I-4J,\ 3I,\ \sqrt2(J-3I)\), with \(J\) the all-ones \(3\times3\) matrix. This follows by summing \((e_i-e_j+f)(e_i-e_j+f)^\top\) over the two leaves at \(j\) and both \(i\ne j\). Constant modes have eigenvalues 1 and 3. On each mean-zero direction the remaining matrix is
\[
 \begin{pmatrix}13&-3\sqrt2\\-3\sqrt2&3\end{pmatrix},
\]
giving \(8\pm\sqrt{43}\). The larger is strictly below 15, so the balanced shape is exactly optimal.

There are seven choices of its central vertex and \(6!/(2!)^3=90\) assignments of the labeled leaves to the three groups. Finally choose one of thirteen actual copies of each of the twelve declared pinned residues. This gives the claimed count.
