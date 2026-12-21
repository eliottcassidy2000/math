# The projective 3-space equality stabilizer is cyclic

Assume the degree-57 Moore graph exists and a maximum coclique has [the projective 3-space equality design PG(3,7)](https://github.com/eliottcassidy2000/math/blob/8a4ad89cc34e7e4d8ae347c89171eacaccabcced/research/moore57-maximum-coclique-equality-graph-local-design.md#degree-400-in-the-equality-graph-is-equivalent-to-a-projective-3-space). Its faithful setwise stabilizer in PGL₄(7) is one of
    1, C5, C25, C7, C19.
This is a list of necessary possibilities, not realizations. It combines [Littlewood's involution exclusion](https://github.com/eliottcassidy2000/math/blob/54e5e1b19dd0e1eaa490f5ff8dedebb2d5d8d18b/research/littlewood-moore-involution-adjacent-partner-matching.md) with [Euler's regular-unipotent and Sylow-seven restriction](https://github.com/eliottcassidy2000/math/blob/1561e20a8ef37fc371a22f1777b67169c4549cc3/research/euler-moore-projective-three-space-seven-symmetry.md). The new steps eliminate order three and then rule out all mixed prime orders.

## No order three

If a projective element has order 3, choose a linear lift T with T³=aI. Determinants give det(T)³=a⁴, so a is a cube in F₇*. Scale T to have T³=I. All three roots of unity are in F₇, so T is diagonalizable. Its nontrivial multiplicity partitions, fixed projective points, and invariant projective lines are:
 
| Multiplicities | Points | Lines | Total |
|---|---:|---:|---:|
| 3+1 | 58 | 114 | 172 |
| 2+2 | 16 | 66 | 82 |
| 2+1+1 | 10 | 18 | 28 |

Indeed an invariant plane in the underlying vector space is a direct sum of eigenspace subspaces. In type 3+1 there are 57 lines in the large eigenspace and 57 mixed lines. In type 2+2 there are two pure lines and 8² mixed lines. In type 2+1+1 there is one pure line and 8+8+1 mixed lines.

The induced graph on fixed vertices contains the projective fixed incidences. It cannot be a star: in the first type there are numerous pointwise fixed lines, in the second there are two, and in the third distinct mixed lines each have two fixed points. It is diameter at most two and girth at least five, since a unique common neighbor of nonadjacent fixed vertices is fixed. Such a graph is regular unless it is a star: its adjacency T fixes degree differences of nonadjacent vertices at zero by commuting T with T²+T=J+D−I. Two distinct degree classes would therefore form a complete join, where triangles and squares enforce a star. A regular fixed graph on f vertices must have f=d²+1. The counts 172 and 28 fail immediately. The count 82 forces d=9, but its two nontrivial eigenvalues solve x²+x−8=0 and are distinct irrational conjugates, so have equal multiplicities on the constant-orthogonal space of dimension 81. This is impossible. Thus no element has order 3.

## No mixing of the surviving primes

The odd part of |PGL₄(7)| after removing 3 has prime factors 5²,7⁶,19. The prior result limits the seven-part of the stabilizer H to 7, so |H| divides 5²·7·19.

* If 19 divides |H|, its Sylow number divides 175 and is 1 mod 19. Among 1,5,7,25,35,175 only 1 qualifies. The subgroup is normal, and central since its automorphism group has order 18 coprime to |H|. Normalize an order-19 lift to have nineteenth power I; its projective centralizer is its ordinary linear centralizer modulo scalars, because any scalar factor in conjugating it must have nineteenth power one. The order of 7 modulo 19 is 3, so the lift splits as an irreducible three-space and a trivial one-space. The projective centralizer is therefore F_(7³)^*, of order 342=2·3²·19. This forces H=C19.
* If 19 is absent but 7 divides |H|, its Sylow number divides 25 and is 1 mod 7, hence is one. The subgroup is central as well because |Aut(C7)|=6. By the prior result the lift is a regular unipotent, a single Jordan block. Its ordinary centralizer consists of invertible polynomials in that block (a commuting map is determined on a cyclic vector). Quotienting by scalars leaves a 7-group; a projective conjugation scalar has seventh power one, hence is trivial. Thus H=C7.
* Otherwise |H| divides 25, so H is abelian. If nontrivial, it centralizes an element of order five. Its normalized lift is irreducible on the four-space because 7 has order 4 modulo 5. Again no conjugation scalar is possible; the projective centralizer is F_(7⁴)^*/F₇^*, a cyclic group. Thus H=C5 or C25.

The projective extreme may have trivial symmetry, so the restriction does not itself exclude its spread assignments or solve Moore-57.

## Which leaves of the switching star can be fixed?

[Neményi obtained the cyclic list independently](https://github.com/eliottcassidy2000/math/blob/f05f4f1be8faaf79fbfcea7632893073c80a3843/research/nemenyi-moore-pg3-coclique-stabilizer-cyclic-orders.md). To distinguish its surviving orders, let the 400 neighbors of the projective coclique be the switches indexed by projective planes. [The comparison component is a star](https://github.com/eliottcassidy2000/math/blob/b06bb75fd43ec81757fc05b8e702c98d78cbd7a1/research/hardy-moore-projective-coclique-component-star.md); the following orbit calculation uses only this labeling and the linear lifts.

* An order-19 element fixes precisely one plane (the irreducible three-space) and one projective point, outside that plane, and no lines. Its one fixed switch therefore keeps the fixed point in the common 343-site residue. The two signed 57-shores each split into three 19-cycles; the common residue is one fixed point and 18 cycles of length 19. The 400 switches are one fixed switch and 21 cycles of length 19.
* An order-seven element is regular unipotent and fixes one point, one line, and one plane, all nested. Its one fixed switch removes the fixed point and adds the fixed line. Each signed 57-shore is one fixed label and eight 7-cycles; the common residue is 49 cycles of length 7. The 400 switches are one fixed switch and 57 cycles of length 7.
* An order-five or order-25 generator acts freely on the switches: every nonidentity power has order five or 25, and the latter has no invariant plane because its order-five power is irreducible. Thus there are 80 five-cycles or 16 twenty-five-cycles, respectively, on the switch labels.

In particular the two possible stabilizer orders with a fixed switch act differently even after forgetting all other switches: order 19 fixes its common point, while order seven fixes across the two differing shores.
