# A six-dimensional walk algebra on the projective seam

Conditional on a hypothetical Moore-57 graph containing an induced order-seven projective plane, the 2,793-vertex, degree-48 outside seam is **1-walk-regular but not distance-regular**. Every seam vertex belongs to 43,200 seam pentagons and 1,996,680 seam hexagons. Every seam edge belongs to 1,800 pentagons and 83,195 hexagons. The plane and the graph are both conditional.

This refines the [two resolutions and Steiner incidence](https://github.com/eliottcassidy2000/math/blob/aae7a121601ac93a4d891e2a510316dd30d681d2/research/moore57-minus-eight-integer-eigenvector-projective-plane-equality.md) and uses the [independently derived exact seam spectrum](https://github.com/eliottcassidy2000/math/blob/ad816c5a74b41251f27618ab2676663246c03f0f/research/moore57-projective-seam-exact-spectrum-and-six-cycles.md) for numerical counts.

## Keep the two crossed incidences

Let C be seam adjacency, N the 343-by-2793 outside-point incidence, P and L the two 57-by-2793 label matrices, and M the projective point-by-line incidence. Write
```
B=NᵀN, S=PᵀP+LᵀL, X=PᵀML+LᵀMᵀP.
```
For seam labels (p,l),(p',l'), X counts the cross-incidences p on l' and p' on l. The Moore matrix identity in the T,T block and in the three off-diagonal blocks gives
```
C² = 56I − C + J − B − S,
CNᵀ = J−Nᵀ,   CPᵀ = J−Pᵀ−LᵀMᵀ,   CLᵀ = J−Lᵀ−PᵀM.
```
Using seven outside-point contacts per block, one point and line label per block, and MMᵀ=MᵀM=7I+J, this closes the full walk span:
```
CJ=48J,    CB=7J−B,    CS=2J−S−X,    CX=14J−7S−X.
```
Therefore every power C^r lies in span{I,C,J,B,S,X}; it has dimension six since C has six distinct eigenvalues. All six generators have constant diagonal. They also have constant values on seam edges: an adjacent pair has no shared plane or outside neighbor (else a triangle), and cannot have a cross-incidence (else a four-cycle through the incident point and line). This proves local walk uniformity on vertices and edges, not vertex transitivity.

Now
```
C³ = 57C − 56I + 38J + 2B + 2S + X.
```
Every distinct pair is at distance at most three. Pairs sharing a point class have B=0,S=1,X=0 and distance three, hence 40 length-three walks. Fix a block (p,l) through an outside point u. Choose any p' incident to l; the other parallel resolution supplies the unique block (p',l') through u in that point class. Because it is a nonincident label, l'≠l. These two blocks have B=1,S=0,X≥1 and also distance three, but have at least 41 length-three walks. Thus distance-regularity fails. In particular the signed two-label information is genuinely finer than distance.

## Exact local cycle ledger

The seam spectrum is 48 once, −1 with multiplicity 342, −1±√7 with multiplicity 56 each, 7 with multiplicity 1274, and −8 with multiplicity 1064. Its fifth and sixth traces are 241,315,200 and 12,659,529,456. The seam is 48-regular and has no triangles or four-cycles. The fifth trace is ten times the pentagon count. Subtract 2793·48(5·48²−6·48+2) from the sixth trace to remove the tree backtracking walks, then divide by twelve for hexagons. This yields totals 24,131,520 and 929,454,540, respectively.

Local counts are constant by the walk algebra. For a vertex, the only possibly nonsimple five- and six-step returns are the tree-backtracking terms just described. For an edge uv, close a length-four or length-five walk from u to v with that edge. The only nonsimple closed six-walks lift to the regular tree, and their number is the same at every chosen edge. Dividing the cycle incidences by 2,793 vertices, or by 67,032 edges, gives the claimed local counts.

This is a conditional structural constraint on the tight −8-mode seam; it does not establish the Moore graph, the plane, or a maximum-cut coloring.
