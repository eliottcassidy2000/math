# Mixed-slot Witt pooling at thickness two is a marked path rank

In the first-two-digit setting with weights (1,1,p,p), use
```
(x^a,J), (y^b,K), ((x+y)^2,J+K−C_p(x,y)),   1≤a,b≤p.
```
Allow any specified collection N of original first-slot degrees at fixed total weight D, with any additional separate slot ceilings absorbed into N. **Mixed residues modulo p now have a closed rank count** for the thickness-two cut, beyond the [one-residue pooling theorem](https://github.com/eliottcassidy2000/math/blob/a2039d2563664b9ae33c03313aa24d10de4a027b/research/weil-witt-pooled-bidegrees-residue-vandermonde.md). The result is in the two-digit ideal regime of the original local tests, not a statement about arbitrary Witt tail gates.

## Build the path

Discard n<a or D−n<b. For k≥0, form the set P_k of pairs (i,−n) modulo p from all surviving n∈N and i,j≥0 with i+j=k, pi≤n and pj≤D−n. Count original monomials before deduplicating these pairs; call that number M. Put one vertex v_k for each k=0,...,floor(D/p).

For each nonempty P_k give one rank unit and take its affine difference space L_k⊂F_p². Interpret its two coordinates as acting on v_(k−1),v_k. If dim L_k=2, mark both vertices. If it is a coordinate line, mark the supported vertex; if it is a line nonzero in both coordinates, put an edge between the vertices. If L_k=0 do nothing. At k=0 the first coordinate is identically zero, so v_(−1) is never used. Let B be the number of nonempty P_k, E the number of edges, and C the number of connected components (including singleton vertices) with at least one mark. Then
```
rank of the actual shear = B+E+C,
simultaneous dimension = M−B−E−C.
```
This needs only two-dimensional affine spans and connected components of a path. Unweighted adjacency alone is insufficient: whether a component carries a vertex mark matters.

## Proof

Normalize as in the [one-residue proof](https://github.com/eliottcassidy2000/math/blob/a2039d2563664b9ae33c03313aa24d10de4a027b/research/weil-witt-pooled-bidegrees-residue-vandermonde.md#proof), writing U=(x+y)/y, W=K/y^p. Modulo U², replace −C_p(u−1,1) by its linear term U, and divide each column by the nonzero sign from x/y=U−1. The actual image of the normalized column with n,i,j is
```
W^k + U(i W^(k−1) − n W^k).
```
Before reducing, inverting y is safe in the third quotient. In fixed degree it merely removes a common power of y. Heads with different n still act by a differing unit 1−nU. The zero-jet image has the basis W^k for occupied k. To enter its kernel every group of columns must separately sum to zero; their first-jet images are exactly the sum of the difference spaces L_k, on adjacent ordered vertices. Edge vectors have nonzero endpoint coefficients, so they are independent on a path, by elimination at an endpoint of each component. On any edge component their span has codimension one, and a coordinate vector at any vertex fills that last dimension, again by propagating the edge relation toward an endpoint. This proves E+C for the first jet and B+E+C in total.

When the slot residues all agree, only the first-coordinate marks remain, recovering the single-residue count at thickness two. In the mixed example at p=5, D=10, a=b=3, N={4,5,6}, there are eight columns and three occupied groups. The k=0 and k=1 groups mark v_0 and v_1, so rank is five and the common space has dimension three (not four). Compared against direct original-coordinate ranks on 1,872 mixed pools for p=3,5,7,11.

The exact endpoint bookkeeping is a useful analogue of the [overlapping Rule 90 cones](https://github.com/eliottcassidy2000/abstract-structures/blob/bb0ca804baa14d72b5106124f8178897be478633/abstract-concepts/collatz-27-rule-90-overlap-depth-127-extreme-marks.md): subtract the common signal first, then retain and track the endpoint components. Here it is a two-jet linear transfer, not an XOR or a statement about prime-gap descent. At shear thickness three, a column can mix three tail-degree positions after eliminating the first jets. Determining a comparably small rank rule there is open in this note.
