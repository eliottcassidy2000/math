# Explicit linear and quadratic Boolean staircase projections with bounded height

The [Boolean staircase split](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6597e71c31a4cd2c6fc4a4b2cba51c23fdf56f6a/research/fermat-unimodular-boolean-staircases-all-size-marks.md) preserves named small faces with a unit minor but does not bound the height of its section. On the **full r-bit cube**, choose a different unimodular section using intervals of a path. No extra axes are needed.

* Degree one has an integral projector of rank r+1 and height **1**, using prefix labels based at the empty set.
* Degree two has an integral projector of rank 1+r(r+1)/2 and height **max(1,ceil(r/2)−1)**, using all nonempty interval labels and the empty label. Only the empty output row can exceed 1 in magnitude. Among sections supported at the empty label and all path-vertex sets of a tree on the r bit positions, this height is optimal.

Both constructions preserve the full appropriate moment read, hence every face already guaranteed by that read in the cited staircase theorem (at least three points in degree one and seven in degree two). These are height bounds for these sections, not lower bounds for unrestricted idempotents, and not two-sided marks.

## Prefix section

Write x=(x_1,...,x_r) for the input bits. Express its degree-one moment column as a linear combination of the moment columns at the length-j prefixes, j=0,...,r, with weights

    1−x_1,  x_1−x_2, ..., x_(r−1)−x_r,  x_r.

The constant row and all coordinate rows match by telescoping. The weights are coefficients in {-1,0,1}. At the prefix columns the weight vector is the corresponding standard unit vector, so this defines a section and an idempotent on the original axes.

## Quadratic interval section

Use x_0=x_(r+1)=0. For the nonempty interval [u,v], use
```
lambda_[u,v] = (x_u−x_(u−1)) (x_v−x_(v+1)),           u<v,
lambda_[u,u] = x_u−x_(u−1)x_u−x_u x_(u+1)+x_(u−1)x_(u+1).
```
The empty coefficient is 1 minus the number of runs of ones. The off-diagonal interval weights are −1,0,1. The singleton weight is also 0 or 1: when x_u=1 it is (1−x_(u−1))(1−x_(u+1)), and when x_u=0 it is x_(u−1)x_(u+1).

For i<j, summing all weights with u≤i<j≤v factors into two telescoping sums and gives x_i x_j. Summing intervals containing i, including the singleton, gives x_i by substituting the singleton expression. Summing all nonempty intervals gives sum_i x_i(1−x_(i−1)), the number of runs; adding the empty weight gives 1. Thus we recover exactly all degree-two moment coordinates. The moment matrix on the anchors is unimodular: order the rows x_i x_j, i≤j (with x_i^2=x_i), by interval containment, and the columns by their respective intervals. Their evaluation is the containment zeta matrix, with the empty label added for the constant. Hence the representation is unique and produces a rank-preserving idempotent. The sharp height on this explicit section is attained at an alternating input with ceil(r/2) runs.

## Why the line is optimal among tree-path sections

For an arbitrary tree on the r bit positions, replace intervals by the unique path-vertex sets indexed by unordered endpoint pairs, allowing identical endpoints. The same containment zeta argument gives a unimodular anchor matrix. Its empty-anchor coefficient as a function of x must be

    1 − sum_i x_i + sum_{ij an edge of the tree} x_i x_j.

It has value 1 at the empty set and 0 on every nonempty path, which proves uniqueness by unisolvence. This equals 1 minus the number of components in the selected induced forest. The most components possible is the independence number of the tree: a component representative from each is independent, and an independent set attains that many components. Every tree is bipartite, so its independence number is at least ceil(r/2). The path therefore attains the best possible maximum magnitude in this class. This exact link is between the projection height and a graph independent-set statistic, not a conclusion about arbitrary named integral columns.
