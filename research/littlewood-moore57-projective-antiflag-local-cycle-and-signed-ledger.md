# The Moore-57 projective exterior is edge-walk-regular at distance equality

Assume a degree-57 Moore graph has two maximal-cut perfect colorings differing on exactly 114 vertices. Use the [projective plane equality case](https://github.com/eliottcassidy2000/math/blob/bc6e4a4bd018e3ac1c31fa4a06c701844c0f98d2/research/moore57-perfect-coloring-distance-projective-plane-seven.md) and the [exterior Steiner design](https://github.com/eliottcassidy2000/math/blob/aae7a121601ac93a4d891e2a510316dd30d681d2/research/moore57-minus-eight-integer-eigenvector-projective-plane-equality.md). Let K be the induced adjacency on the 2,793 antiflags X, and Z the 343 vertices missing the plane. Then **K has diameter three and is 1-walk-regular**: for every length, each vertex has the same closed walk count and each oriented edge has the same endpoint walk count. In particular **every edge lies in 1,800 pentagons and 83,195 hexagons of K**. This strengthens the [exact spectrum and total cycle census](https://github.com/eliottcassidy2000/math/blob/ad816c5a74b41251f27618ab2676663246c03f0f/research/moore57-projective-seam-exact-spectrum-and-six-cycles.md) to pointwise constraints on any equality configuration.

## Six small matrices control every entry of every power

Let C,D be the antiflag-to-point and antiflag-to-line incidence matrices. Let B be the antiflag-to-Z Steiner incidence. Let N be the 57-by-57 point-to-line incidence matrix of the projective plane. On X put
```
 W = CCᵀ + DDᵀ, U = BBᵀ, H = C N Dᵀ + D Nᵀ Cᵀ.
```
The full Moore adjacency satisfies A²+A=56I+J. Its mixed blocks give (K+I)C=J−DNᵀ, (K+I)D=J−CN, (K+I)B=J. Since N has row/column sums eight and NNᵀ=NᵀN=7I+J, this gives
```
 K I = K,  K J = 48J,
 K² = 56I + J − K − W − U,
 K W = 2J − W − H,
 K U = 7J − U,
 K H = 14J − H − 7W.
```
Thus every power of K is in the span of I,K,J,W,U,H. All six matrices have constant diagonal. On an edge of K they have the respective entries 0,1,1,0,0,0. The first two mark matrices vanish there because a shared point/line/Z neighbor would close a triangle. The cross-incidence H vanishes because a point of one antiflag on the other antiflag's line would close a 4-cycle. This is why a scalar trace, which normally supplies only a mean, supplies every local count here.

The same ledger gives
```
 K³ = 57K − 56I + 38J + 2W + 2U + H.
```
Every off-diagonal entry is positive. Two distinct antiflags with the same point have no edge or common neighbor in K, since they already share that plane neighbor. Hence the diameter is exactly three.

Write E=2793·48/2. The known trace gives 24,131,520 pentagons and 929,454,540 hexagons. For pentagons, the number through an edge is 5 times the total divided by E. For hexagons, the walks counted by a length-five return along an oriented edge either close a simple hexagon or backtrack; fewer than six steps cannot produce a nonsimple reduced even circuit in girth five. The backtracking count (5d²−6d+2) per directed first edge is the universal d-regular tree count at length six, where d=48. Thus the number of hexagons through an edge is 6 times the total divided by E. Numerically the two quotients are 1800 and 83195. The corresponding per-vertex counts are 43,200 and 1,996,680.

## A separate signed check on any perfect coloring

Take one of the two equality colorings and let f,z be its sign words on X,Z. Its plane contributions are +1 on the points and −1 on the lines, or vice versa, so they cancel on X. The full equation (A+8I)x=1 gives
```
 (K+8I) f + B z = 1,
 Bᵀ f + 8z = 1.
```
Every point or line class of X has sign sum one; therefore f has sum 57, and z has sum −7. As (K+I)B=J, the integer vector u=(7f+Bz)/2 satisfies Ku=−8u. Its magnitude at an antiflag is the number of its seven Z neighbors with the same sign, so positive and negative masses are both **4,200**. Also BᵀB=56I+J, giving ‖u‖²=**29,400**. This signed incidence constraint is an additional local target for any reconstruction of the equality design.

The reuse here is the separation used in the [single-star residual ledger](https://github.com/eliottcassidy2000/math/blob/1110e77cb8dfbe5177868c5eb2ac114fe8025550/research/fermat-moore57-cut-energy-gap-and-single-star-defect.md): keep the named contact register long enough to identify pointwise structure. Neither the diameter result nor the signed ledger proves the graph or the equality case exists.
