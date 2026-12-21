# Only a nonsplit involution can preserve the projective 3-space extreme

Assume the [projective 3-space extreme](https://github.com/eliottcassidy2000/math/blob/8a4ad89cc34e7e4d8ae347c89171eacaccabcced/research/moore57-maximum-coclique-equality-graph-local-design.md) in a hypothetical degree-57 Moore graph. An involution stabilizing its 400-point coclique acts faithfully in PGL₄(7), since the exterior vertices are determined by their projective line labels. Lift its action to T with T² scalar. If that scalar is a square, rescale so T²=I. The two possibilities have eigenspace dimensions 1+3 or 2+2, and their fixed labels are:

| Split type | Fixed points | Fixed lines | Total |
| --- | ---: | ---: | ---: |
| 1+3 | 58 | 114 | 172 |
| 2+2 | 16 | 66 | 82 |

Indeed an invariant two-space splits into eigenparts. At 1+3 there are 57 lines within the three-space and 57 sums of one-space directions from the two eigenparts. At 2+2 there are the two eigenspaces and 8² sums of directions. In either case the fixed induced graph is not a star: inside the large eigenspace one finds a fixed point of degree at least two incident with a fixed line of degree eight (the point can use a mixed invariant line for the second incidence). The [fixed-subgraph argument](https://github.com/eliottcassidy2000/math/blob/1561e20a8ef37fc371a22f1777b67169c4549cc3/research/euler-moore-projective-three-space-seven-symmetry.md) then makes the induced graph regular with size d²+1. The 172 case is impossible by size. At 82 one would need degree nine; the roots of x²+x−8=0 are irrational and their conjugacy forces equal multiplicities 40, contradicting trace zero.

If the scalar is nonsquare, T equips the four-space with an F₄₉-vector-space structure of dimension two. No projective point is fixed. Its invariant two-spaces over F₇ are exactly the F₄₉-lines, forming a spread of 50 projective lines. Therefore any surviving involution fixes 50 exterior vertices, *all in a single spread*. Its fixed graph is either a star or a degree-seven Moore graph (a Hoffman–Singleton graph): size forces degree seven if regular. This does not eliminate either of those options nor assert an involution exists in a compatible assignment.

Combined with the earlier order-seven obstruction, the spread ansatz cannot assume split projective sign changes, any projective transvection, or a 7-group larger than seven. These are restrictions on symmetry of a conditional model, not obstructions to unsymmetrical models.
