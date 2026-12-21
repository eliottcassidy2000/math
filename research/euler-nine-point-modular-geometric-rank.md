# Geometric rank distinguishes the two nine-point group laws in characteristic three

Consider the addition tensor T_G of an abelian group G of order nine, with entries 1[g+h=k]. Work over an algebraic closure of F₃ to take dimensions. These are the split and cyclic nine-point translation laws found in the elliptic tournament work. All three flattenings have rank nine for both laws; nevertheless the geometric ranks are different:
  
| Law | Group algebra | Geometric rank |
| --- | --- | --- |
| C₉ | k[t]/(t⁹) | 9 |
| C₃ × C₃ | k[x,y]/(x³,y³) | 7 |

This is an exact dimension calculation, not a Tate-conjecture consequence. Geometric rank is used in the sense of [Kopparty–Moshkovitz–Zuiddam](https://arxiv.org/abs/2002.09472). The group tensor is the multiplication tensor of the group algebra; its zero-pair variety is {(a,b): ab=0}. Writing d_r for the dimension of the locus where multiplication by a has rank r, the projection to a has a vector space fiber of dimension 9−r on each such locus. Therefore geometric rank is 9−max_r(d_r−r). Each flattening is full because a·1=a and the product map is surjective.

## The cyclic law

In k[t]/(t⁹) the nonzero elements of valuation j have dimension 9−j and act with rank 9−j. The zero element adds another stratum with difference zero. Hence the geometric rank is nine.

## The split law

Use the degree layers (1,2,3,2,1) of A=k[x,y]/(x³,y³). Classify a by its first nonzero degree:

* Degree 0: the units give dimension nine, rank nine.
* Degree 1: dimension eight, rank six. The linear part of a can be completed by a linear form b to an invertible two-by-two matrix. Since every element of the maximal ideal cubes to zero, x↦a and y↦b defines an endomorphism, and it is invertible by the associated graded filtration. Multiplication by a therefore has the rank of multiplication by x, namely six.
* Degree 2: write its leading form as A₀x²+B₀xy+C₀y². The map degree 0→2 has rank one. The block degree 1→3 has matrix [[B₀,A₀],[C₀,B₀]], and degree 2→4 is a nonzero linear form. Higher terms do not change the rank: degree 0 contributes its own independent leading term, and degree 2 already fills the top degree, absorbing the higher correction on degree 1. The resulting rank is four off the cone B₀²=A₀C₀ and three on the nonzero cone. The respective stratum dimensions are six and five, giving the same difference two.
* Degree 3: dimension three, rank two, by the nondegenerate pairing between degrees one and three.
* Degree 4: dimension one, rank one. The zero stratum contributes zero.

Thus max(d_r−r)=2 and geometric rank is seven. The rank-drop cone is exactly the discriminant-zero cone for binary quadratics in characteristic three (where 4=1). This is the two-axis residue of the split chart, absent from the one-variable cyclic chart.

## Resource consequence and scope

A triangular network with dimensions (3,3,3) has matrix-multiplication geometric rank seven (rank stratification of 3-by-3 matrices gives min_r( (3−r)²+3r )=7). Hence geometric rank alone rejects that budget for the cyclic law and not the split law. Neither law actually fits those wires: all external flattenings have rank nine, so all local maps out of the nine-dimensional paired-wire spaces would have to be invertible. Every nonzero slice of matrix multiplication has rank a positive multiple of three, whereas each group algebra has a rank-one slice: multiply by the sum of all group elements, mapping a to its augmentation times that sum. This illustrates three different observables: flattenings agree; geometric rank distinguishes; minimum slice rank also detects a restriction the split geometric rank does not detect.
