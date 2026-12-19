# Three shared carry views detect exactly rectangular back-edge cuts

The [module profile theorem](./tournament-shared-carry-module-profile-and-rank-three-separation.md) and [Shannon's parallel module identity](https://github.com/eliottcassidy2000/math/blob/729eebd82b3bc00e40b411e7f6b95066f3757e34/research/shannon-tournament-shared-carry-module-identity.md) identify what two views keep. With **three** fair private-edge comparisons on the same register, the exact next invariant is a rectangular pattern across a cut, not a second count of nested collisions.

Take three independent masks on the vertices of a tournament T on n vertices. Average the product of their three carry signs over one common fair private-edge register. This keeps exactly those triples whose outgoing cut XOR is empty. Let u be the number of proper nonempty sets E with all edges E→E^c. Let r be the number of proper nonempty E for which the reverse edges across the cut, from O=E^c to E, form a nonempty complete rectangle O'×E' (with no other reverse arcs). Orientations within E and O are unrestricted. When the vertex masks are all fair, the third moment is

    [6·2^n − 4 + (3·2^n − 2)u + 6r] / 2^(3n).

Here u=s−1 for s strongly connected components, as only initial component segments yield one-way cuts. Thus on strongly connected tournaments this third view detects exactly r.

## Boolean reduction to a 2-by-2 marked seam

Label each vertex by its membership vector a∈F_2^3. For an arc i→j to make no contribution to the cut XOR, its endpoints must satisfy

    a_i · a_j = a_i · (1,1,1)

over F_2. Split vertices into even and odd signatures. Inside the even class the only possible signatures are 000 and *at most one* weight-two vector B: distinct weight-two signatures have dot product 1. Inside the odd class the only possibilities are 111 and *at most one* weight-one vector e: distinct unit vectors have dot product 0. Repetition and the indicated pair within either class satisfy the condition in either orientation.

Across E and O, the zero even signature must point to every odd signature; the weight-two signature must point to 111. Between B and e the direction is always even to odd when e is off the support of B, and reversed when e is on its support. So a nonempty reverse relation is precisely a rectangle between the vertices with these two noncentral signatures. Its two supports are uniquely read from the observed graph. There are six choices of the pair (B,e) with e on B, yielding six labelings of each nonempty rectangular cut. A cut with more complicated reverse edges cannot appear.

If the nontrivial cross-cut is wholly forward, let E*=2^|E|−1 and O*=2^|O|−1 be the choices of nonempty decorated subsets. The number of ways is 1+3E*+3O*+3E*O*=3·2^n−2. The four cases are: no decorations, one of the two shores decorated, or both with e uniquely off B. Finally all-even and all-odd assignments each contribute 1+3(2^n−1). This proves the identity.

## A common tunable bias reads the rectangle weights

For independent vertex selection probability x (same across all three masks, still fair private edges), put v_j=x^j(1−x)^(3−j) for j=0,1,2,3. Each nonempty rectangle contributes exactly
[
6, v_0^{|E\setminus E'|} v_2^{|E'|}
   v_1^{|O'|} v_3^{|O\setminus O'|}.
]
In particular on strongly connected tournaments the tunable third-bias function recovers the distribution of the weighted sizes 2|E'|+|O'|+3|O\setminus O'| after subtracting the all-even/all-odd baseline
[
3(v_0+v_2)^n-2v_0^n + 3(v_3+v_1)^n-2v_3^n.
]
The unnormalized Bernstein monomials are independent. This is a weighted profile, not a claim to recover the four sizes separately from one common x.

The two order-six score twins in the module note both have r=14: the fair three-view numerator is 464 for each. At x=1/3, their rectangle polynomials differ, explaining why the biased third view separates them even with unbiased private edges. This is a finite orientation result with the 2-by-2 seam forced by the binary dot product. It does not assume an independent-bit law for actual prime gaps.
