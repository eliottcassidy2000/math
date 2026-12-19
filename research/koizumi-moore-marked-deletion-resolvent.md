# Marked deletions recover the adjacency hidden by the Moore spectrum

Use [the signed domino formula on a bipartite double cover](https://github.com/eliottcassidy2000/math/blob/dc3f48b65477da8e101992755e453878901f28ad/research/koizumi-signed-domino-moore-double-cover-ladder.md). Let H be a diameter-two Moore graph of degree d, with adjacency A, and write P(x)=det(xI−A), Q(x)=x²+x−(d−1). For a named set S of vertices delete their two lifts in every base layer. The base graph becomes the double cover of H−S, so its signed count uses P_(H−S)(x_j)P_(H−S)(−x_j), with the usual path eigenvalues.

The exact marked polynomial is
```
P_(H−S)(x) = P(x)/Q(x)^|S| · det[(x+1)I_S + A[S] + J_S/(x−d)].
```
Indeed the Moore equation gives the full resolvent ((x+1)I+A+J/(x−d))/Q(x). The principal-minor identity for an inverse then gives the formula; it extends by polynomial continuity where individual rational factors have poles.

For a singleton this read is independent of the vertex. For a two-vertex set the factor after P(x)/Q(x)^2 is
```
(x+1+c)^2 − (b+c)^2,   c=1/(x−d),   b=1 if the vertices are adjacent, 0 otherwise.
```
So deleting a single marked position cannot distinguish any Moore candidates of fixed degree, and two marks are the first to read a genuine positional bit. This carries over to a concrete signed count at three layers in the paper’s odd-height parameter n=3 (two physical layers), at d=7 or 57. Here neither x=1 nor x=−1 is a pole. For nonadjacent marks the product of the two displayed factors is 0, because the x=−1 factor vanishes. For adjacent marks it is nonzero: at x=−1 the factor is −1+2/(d+1), while at x=1 it is 3+2/(1−d). Hence the two-layer signed deletion test vanishes exactly for a nonedge in these degrees.

The formula also limits what this probe can learn: deletions supported on any specified induced subgraph read only that induced adjacency matrix, not its extension to the rest of the graph. This is the same discipline as the archived one-anchor tournament tomography: name the seam before using the aggregate determinant, and distinguish an exact read from an existence proof. No degree-57 existence claim follows.
