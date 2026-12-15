# Count minimal Paley repair histories on the pair-incidence graph

The [sharp C−1 switch bound](https://github.com/eliottcassidy2000/math/blob/c24051d087ab6b19c528edf9ab153779d8a03aa6/research/paley-prime-subline-components-exact-switch-connectivity.md) admits an exact count of attaining **histories**, not just the minimum. A history is a sequence of face-level switched pairs, starting from the canonical gluing. Distinguish histories even if they produce the same final pairing.

Let C be the number of original connected components, and e_i(x) the number of physical edge copies in component i over the named unordered direction pair x. On the component set define weights
```
w_ij = Σ_x e_i(x)e_j(x).
```
The number of minimal oriented-preserving histories is **(C−1)! times the weighted spanning-tree count of w**. Here an orientation is fixed on each original component. If both cross-switch choices are permitted (and no orientation condition is imposed), multiply by 2^(C−1).

Indeed a minimal history can only merge current components, since each move can lower their number by at most one. Under a cross merge, the number of physical edges of each named pair in the union is the *sum* of its counts in the two inputs: two edge copies are replaced by two. Between two clusters A,B, the number of oriented cross switches is consequently Σ_{i∈A,j∈B}w_ij, independent of the previously chosen switches. There is just one orientation-preserving matching of the four oriented sides that crosses the two components. With orientation dropped there are two. Consequently the history count follows the same recurrence as adding one edge at a time on a weighted multigraph, always between distinct components of the edges added so far. The chosen edges finish as a spanning tree, and any order of its C−1 links works. This yields the formula without asserting a canonical identification of each physical switched edge with one original graph edge.

## Smaller determinant from direction pairs

Put B=p+1, d=binom(B,2), and let U be the component-by-pair incidence matrix (one when the direction pair occurs in its prime subline, zero otherwise). Each component has the same number k of physical edges above each included pair: k=(p−1)/4 in the nonorientable prime component or (p−1)/2 in the oriented one. Every pair occurs in the same number λ of components by transitivity. Thus the weighted Laplacian of w is
```
k² (dλ I_C − U U^T).
```
This also works when two components have the identical prime subline: their full overlap gives weight k²d, not a single ordinary link. On the set of E=binom(q+1,2) named pairs let L_pair = dλ I_E − U^T U. It is an ordinary weighted Laplacian (different pair columns are joined by their number of shared components). Both graphs are connected by the same incidence connectivity. When C≥E, the nonzero singular-value correspondence gives the exact smaller matrix formula
```
τ(w) = k^[2(C−1)] · (dλ)^(C−E) · E/C · τ(L_pair).
```
To see this take the product of the nonzero Laplacian eigenvalues and divide by the number of vertices on each side. The extra C−E eigenvalues on the component side are all dλ before scaling. The matrix-tree theorem makes τ(L_pair) any cofactor of the pair Laplacian, requiring no enumeration of histories or choices of actual switches.

For the oriented F₂₇ example C=819, E=378, k=1, d=6 and λ=13 (pairs occur on 13 prime sublines). The component exchange graph has degree 72, and its weighted tree factor is exactly 78^441·(6/13) times the 377×377 pair cofactor. All counted oriented histories end in a sphere made from the same marked triangles. The count addresses gluing information omitted by the face list, not a geometric invariant of an unmarked sphere.
