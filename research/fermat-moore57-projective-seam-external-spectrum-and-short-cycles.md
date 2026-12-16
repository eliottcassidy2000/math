# The 2,793-vertex projective seam exterior has a forced spectrum

Assume Moore-57 exists and contains the induced order-seven projective-plane seam from the [114-site equality case](https://github.com/eliottcassidy2000/math/blob/bc6e4a4bd018e3ac1c31fa4a06c701844c0f98d2/research/moore57-perfect-coloring-distance-projective-plane-seven.md). Let X be its 2,793 anti-flag contact vertices and Y the 343 remaining vertices. The [two Steiner resolutions](https://github.com/eliottcassidy2000/math/blob/f944f209f85abd9a3ca8328253272da942dc58ec/research/moore57-projective-plane-seam-resolvable-steiner-343.md) determine more than quotient degrees: the graph M induced on X has the following entire adjacency spectrum.
```
48^1, (-1)^342, (-1+sqrt(7))^56, (-1-sqrt(7))^56, 7^1274, (-8)^1064
```
Here superscripts are multiplicities, not powers. In particular it has exactly **24,131,520 pentagons and 929,454,540 hexagons**. Its diameter is three, and the distance-three pairs have a named interpretation in the resolutions.

## The three readout spaces

Let P,L be the X-by-57 one-hot label matrices of the point and line of each anti-flag. Let C be the 57-by-57 point-line incidence matrix, and B the Y-by-X Steiner incidence matrix. Use J for an all-ones matrix of the indicated shape. Unique common neighbors and triangle-freeness give
```
MP=J−LC^T−P,      ML=J−PC−L,      MB^T=J−B^T.
```
Indeed an anti-flag (p,l) has one X-neighbor in point class q exactly when q is not on l and q differs from p, by the point class matching law. The line equation is dual. For x in X and y in Y, a shared neighbor lies in X, exists exactly when x,y are nonadjacent, and is unique; this is the third equation.

The Steiner law gives BB^T=56I+J, so B^T has a 342-dimensional centered image, of eigenvalue −1 for M. Both resolutions give BP=BL=J, so this image is orthogonal to the centered P,L images. The latter together have dimension 112: their diagonal Gram blocks are 49I, and their cross Gram block is J−C, whose centered singular values equal sqrt(7) since CC^T=7I+J. On these two centered images M acts in coefficient coordinates as
```
[−I  −C  ]
[−C^T −I ]
```
yielding the two conjugate eigenvalues, each of multiplicity 56. The constant eigenvalue is 48, the degree inside X.

The X-by-X block of A²+A=56I+J is
```
M²+M=56I+J−PP^T−LL^T−B^TB.
```
On the 2,338-dimensional remaining orthogonal complement this reduces to M²+M=56I, giving eigenvalues 7 and −8. The zero diagonal of M determines their multiplicities by trace.

## Named distances and three-step contacts

Two distinct vertices of X have distance three inside X exactly when they share a plane point, share a plane line, or share a Y-neighbor. These conditions are mutually exclusive by the girth and the two resolutions. Such a pair has no X-edge or X common neighbor, as it already shares a neighbor outside X. Conversely every nonadjacent pair meeting none of the three conditions has its unique common neighbor in X.

For the existence and exact count of three-step paths, multiply the quadratic identity above by M and use the three readout equations:
```
M³ =57M−56I+38J+2(PP^T+LL^T+B^TB)+LC^TP^T+PCL^T.
```
There are exactly **40** three-step paths for a pair sharing a point or line. A pair sharing a Y-neighbor has **40, 41 or 42**, with the additional term counting the two oppositely crossed projective incidences. Thus each contact vertex has exactly 48+48+7·56=488 vertices at distance three. The identity keeps the two named incidence flags all the way to the third power.

## Short-cycle arithmetic

The fifth trace is 241,315,200. Since there are no triangles, every length-five closed walk is a simple pentagon. The sixth trace is 12,659,529,456. At degree d=48, each root supports 5d³−6d²+2d closed tree-pattern walks of length six (the five Dyck up/down patterns). There are no triangles or quadrangles, so the only other length-six closed walks are simple hexagons. Subtract the tree contribution and divide by 12.

This is a conditional structural restriction, not an existence proof for Moore-57, its plane seam, or the Steiner design. The spectrum and the named path counts are necessary checks for any proposed X–X gluing.

## If two perfect colorings differ precisely on this plane

Orient the first coloring so its restrictions to the plane are + on points and − on lines. Write x,y for its restrictions to X,Y. The point and line class sums of x are 1 and hence sum(y)=−7. The perfect-color equation gives Mx+8x+B^Ty=1 and Bx+8y=1. The new integer vector
```
w = (7x+B^Ty)/2
``
extends by zero to a −8 mode of the full graph. Indeed Mw=−8w by the third readout equation and sum(y)=−7; B w=0 by BB^T=56I+J, and P^T w=L^T w=0 by the resolution sums. Each |w_j| counts the number of vertices of the same color as j in the one Y-block at j. As x^T B^T y=−2751 and ||B^T y||²=19257, these 2,793 named counts have sum **8,400** and square sum **29,400**. This keeps additional marked information about the coloring that the seam spectrum does not record.