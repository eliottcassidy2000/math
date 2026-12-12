# Lifting ternary escape through arbitrary permutations; the S3 obstruction

This note applies the [scalar ternary escape theorem](https://github.com/eliottcassidy2000/each-problem/blob/0ea70234861872919c19135210ebcc7216df6467/erdos-600/arbitrary-ternary-cover-cap-two-escape.md) to covers of the same 81-point affine-polar base. It extends the order-three quotient argument beyond abelian and regular covers. It does not settle Erdős #600 or assert that every degree-three quotient escapes.

## Escape ascends through a quotient of permutation covers

A permutation-voltage cover has a fiber at every base vertex and a bijection over each oriented base edge, with the opposite orientation carrying its inverse. A triangle-preserving cover lifts every base triangle to triangles. Equivalently, the product around any base triangle is the identity permutation. Each old edge in this cover lies in exactly one triangle, since the base has that property.

Let there be a fiberwise surjection onto a quotient cover, commuting with all edge bijections. For a nonadjacent base pair u,v write F_i for the six bijections between their fibers obtained by following the six two-step walks. They commute with the quotient as well. If a quotient edge between points x̄ and ȳ is witnessed by one or two F_i, choose one witnessing two-step walk i. For every point x over x̄ insert (x,F_i(x)). These edges form a matching, because F_i is a bijection. Their witness counts upstairs are positive and bounded by the quotient count. All other new triangles must use exactly one new edge. An old edge receives at most one new triangle: it cannot have both endpoints in the two selected fibers, and its endpoint in the fibers is incident to at most one new edge. Thus the book cap remains two.

If the downstairs matching inserts edges at a fixed nonadjacent base pair, apply this to all its edges at once. The matchings upstairs don't interfere: different quotient edges have disjoint endpoints. This is not a claim that an arbitrary matching using many base pairs can be lifted safely.

In particular, for a connected cover with cyclic monodromy on a three-block quotient, the scalar theorem gives a full matching at one nonadjacent base pair. The lift is still a full matching, of size N/81. In the regular case this applies to **any** finite deck group with a quotient of order three, whether or not the deck group is abelian.

## An exact K3,3 dictionary for the noncyclic degree-three quotient

The transitive noncyclic degree-three monodromy group is S3. Write n_g for how many of the six two-step permutations are g. A nonadjacent pair has no eligible chord in this degree-three cover exactly when every return multiplicity is divisible by three, or equivalently when the sum of the six permutation matrices is zero over F3.

Each cell (a,b) in a 3-by-3 permutation matrix lies in exactly one even and one odd permutation. Conversely any even permutation and odd permutation agree on exactly one input, because their relative permutation is a transposition. Thus the nine cells are exactly the nine edges of K3,3 on the even and odd permutations. The zero-matrix conditions say n_e + n_o = 0 mod 3 on every edge of this K3,3. Therefore all even counts have a common residue t and all odd counts have residue −t. If t is nonzero, the least possible total of the six nonnegative counts would be 3·1+3·2=9, more than the six walks. Hence every n_g is divisible by three.

This proves a local equivalence: a nonadjacent base pair has an eligible chord in the natural degree-three S3 cover if and only if it has one in the associated regular S3 cover. In the regular cover the return multiplicities are precisely the n_g, since right (or left) multiplication by different group elements sends a fixed element to different targets. The argument uses the six-walk bound. For nine walks the matrix condition can hold with all even counts 1 and all odd counts 2, while regular return classes are eligible.

The remaining step in this branch is substantive: rule out globally consistent S3 path multisets of type 6 or 3+3 at every nonadjacent base pair. The scalar theorem does not do this, because S3 has no cyclic quotient of order three.
