# 1,826 positive ties at depth six via Hall and a fourth moment

Conditional on a degree-57 diameter-two Moore graph, its farther-neighbor endpoint has a positive-comparison rank certificate of depth six with at most 1826 ties. This does not prove existence and leaves the lower bound 1730 open. Extend the [weighted tree method](https://github.com/eliottcassidy2000/math/blob/914eeb796a4554ce38313a8d0258abfde8344fd6/research/gauss-moore-weighted-tree-ties-depth-six.md) and [Turing's reparenting](https://github.com/eliottcassidy2000/abstract-structures/blob/541568875317705f58fb6df363084bb7f1562c75/concepts/marked-path-jet-comparison/moore-eight-shore-reparented-pins.md) from component indicators to the full rational kernel of a large shoreline.

Let o be the root and A the Moore adjacency. P is the -8 projector, 15P=7I-A+J/65. Each of the 57 leaf shores has 56 vertices; any two shores are joined by a perfect matching, by the unique-common-neighbor property. Let S be all leaves in 39 shores (2184 labels) and B=A[S]. Then B is 38-regular, triangle- and square-free, and preserves shore constants and their orthogonal complement W. On shore constants it acts as K39. Write k for the dimension of eigenvalue 7 in W.

## Fourth-moment pin budget

The traces of B^j restricted to W for j=0,1,2,3,4 are respectively
    2145, 0, 81510, -54834, 4139226.
Indeed, on the full 38-regular bank the corresponding trace counts are 2184,0,2184*38,0,2184*38*(2*38-1); the last follows by classifying length-four closed walks in a graph with no four-cycle. Subtract the moments of 38 once and -1 38 times. Let q(x)=6x^2+37x-49. In the sum of q(lambda)^2 over W the eigenvalue 7 occupies k*504^2, and all other terms are nonnegative. The listed moments give trace q(B|W)^2=193475295, so k<=761.

The kernel of P on coefficient vectors supported on S is exactly this 7-eigenspace of B|W. A vector in the kernel supported on leaves has zero sum by the row at o, then is a 7-eigenvector on S. The shore-constant sector has neither eigenvalue 7 nor a nonzero projection of such a vector. Conversely, a zero-sum eigenvector of B at 7 extended by zero has zero quadratic form for the PSD P and is annihilated by P. Choose k pin coordinates inducing an isomorphism on this kernel, and remove every other label of S, writing H for the removed set. P is injective on vectors supported on H. Each pin is forced to have f_x=0 for every f in im(P) vanishing on H: use the kernel vector whose pin coordinates are 1 at x and 0 elsewhere.

## Hall: each pin gets its own outside leaf

Reserve two of the 18 outside shores; use the other 16 for children. For any pin subset X of size s<=761, write its indicator as the sum of its shore-constant projection and a shore-contrast vector. By matching, A from the 39 selected shores to the 16 candidate shores maps the constant projection to the uniform vector s/56 on each outside shore. The contrast part on the candidate shores remains shorewise zero-sum, so it is orthogonal to that image. On the globally zero-sum space, A+I/2 has norm 15/2; its cross-shore block is unchanged from A. The input contrast squared norm is at most s-s^2/(56*39). Thus the vector of neighbor degrees of X on these outside shores has squared norm at most
    16*s^2/56 + (225/4)*(s-s^2/(56*39)).
Its sum is 16s. Cauchy-Schwarz gives at least s nonzero coordinates, since
    256 >= 225/4 + 761*(16-(225/4)/39)/56.
Consequently Hall gives distinct outside children for every pin.

## All tree cuts survive

Reparent each assigned child from its old center to its pin. This is still a tree. Retain all labels outside S, plus the k pins. A coefficient vector supported on the removed labels lies in ker P only if zero; as in the earlier weighted-tree proof this implies the projected differences along the retained tree span E_+.

An outside leaf has a nonzero singleton flow functional: if a vector supported on H and that leaf with nonzero coefficient at the leaf were in ker P, the root equation would force its total sum zero and its parent equation would then force the leaf coefficient zero. A pin with a child inherits the child's nonzero flow because every allowed f vanishes at the pin. Finally, if a center cut were zero, a vector z equal to its indicator plus coefficients supported on H would lie in ker P. The vector (7I-A)z must then be constant. Its o-row is -1 because the cut contains exactly one center. Its row at a distinct reserved center is zero: its leaves were not reparented and none lies in this cut. Contradiction.

All tree cuts therefore admit one simultaneous nonzero rational flow f in im P zero on H, by avoiding finitely many proper hyperplanes. Each edge relation F(e_v-e_u), F=A+8I, has positive mass 63. Orient the edges by flow sign and weight the legal direct dyadic ties by the absolute flows. Their cross terms cancel because Ff=0. All projected edge relations' squared lengths then vanish, giving the desired full rank certificate. The tree size gives 3249-(2184-k)<=1826 comparisons. Neither the weights nor the large character register consumes dyadic depth.
