# One fivefold integral reverse for every refinement factor

The [odd-factor parity reverse](https://github.com/eliottcassidy2000/math/blob/03db1e13c989ecfd7bdc1d08cce2ff34affd6b63/research/golden-geodesic-tournament-carrier-reverse-and-fivefold-optimum.md) composes and retains all icosahedral rotations. The [full-symmetry cycle reverse](https://github.com/eliottcassidy2000/math/blob/fbc2a25b2b21715f02ddfa2ff7f6294ebc596db5/research/golden-geodesic-full-equivariance-on-cycle-registers.md) even composes on a dyadic ladder, on valid cycles only. Here is a different joint optimum: **one fivefold choice gives carrier-local simplicial reverses over Z that compose on every chain for every divisibility ladder, including mixed odd and even factors.** No averaging or renaming is needed between rounds. The loss of full rotation symmetry at even factors is [unavoidable for a local reverse](https://github.com/eliottcassidy2000/math/blob/c833290cba3ec759d3b43b45f57767e8b2b0d561/research/golden-geodesic-exact-local-inverse-symmetry-and-orientation-tags.md).

## The exact tournament branching

Work on the antipodal projective icosahedron Q₁. Choose a fivefold axis. Its projective vertices are the pole P and the five neighbors a₀,…,a₄ of a chosen lift of that pole, taken as projective pairs. Q₁ has ten triangular faces and one edge between any pair of its six vertices: the neighbors of any spherical vertex project to the five other projective vertices (no neighbors are antipodal). Five faces are {P,a_i,a_(i+1)}. The other five form one orbit under rotation (no nontrivial order-five rotation fixes a three-element set). Each edge of the quotient is in two faces. Hence among the other five faces each adjacent pair of the cyclic a_i occurs once and each diagonal pair twice. This forces their orbit to be {a_i,a_(i+1),a_(i+3)}: each three-set in that orbit has one adjacent pair, whereas the other orbit of three-sets has two.

Orient P→a_i and on the ring orient a_i→a_j iff j−i mod 5 belongs to {1,3}. This is a genuine C₅-invariant tournament. The five pole faces are transitive because P is a source. The other faces have order a_i→a_(i+3)→a_(i+1), with the direct arc a_i→a_(i+1). Thus every geometric triangle is a marked transitive face, and its order agrees with the shared edge order on all seams. The whole K₆ does not become transitive; only the face conditions matter. The other common cyclic orientation {1,2} would make precisely the five non-pole faces cyclic and fail to supply this coordinate convention.

## The local rule

On each ordered original face, put the vertices at (0,0),(0,1),(1,1), in that order. A frequency-f mesh has lines u=i/f, v=j/f and v−u=k/f in the ordered triangle 0≤u≤v≤1. On a frequency-g vertex set
```
R_(f←g)(u,v) = (floor(fu)/f, floor(fv)/f),     f divides g.
```
On an original edge this just rounds its unit parameter toward the lower vertex in the fixed edge orientation, regardless of which parent face supplies coordinates. Hence the maps glue, and rotation preserves them since it preserves the ordered faces.

A fine grid edge changes its two integer fine coordinates by one of (1,0), (0,1), (1,1) or their negatives. Flooring into the coarser grid sends this to zero or to one of the same edge types. The three images of a fine face are thus equal in part, or are three pairwise adjacent vertices of the coarse triangular grid, in which case they bound an elementary triangle. This gives a simplicial map. For locality at the intermediate mesh, each coordinate strip for u,v is preserved, including equality on a grid line. Also if f(v−u) lies between j and j+1, floor(fv)−floor(fu) is j or j+1, and if it equals j, that difference equals j. Every half-plane defining the coarse carrier is therefore respected. The same map applies to a transported integral mark by the named inclusion of its carrier coefficient.

On signed chains the simplicial map is integral, with collapsed simplices sent to zero. It fixes each old vertex and is carrier-local, so precomposing with subdivision gives the identity in every degree: the boundary of the unique top cell of a simplex is injective in its top-degree copy, and induction fixes the old boundary. It is simultaneously a section inverse on the coarse cycle register and a chain map on noncycles; no statement about a physical minimum read support is needed.

## Composition and the role of hypergraphs

For f|g|h each coordinate obeys
```
floor((f/g) floor(g x)) = floor(f x),
```
because g/f is a positive integer. The original face chart never changes, and shared-edge maps agree. Therefore R_(f←g) R_(g←h)=R_(f←h) on vertices and on signed chains. In particular 120→240→480 and arbitrary mixed ladders may use the very same integral branch, not separate choices from an invariant averaging formula.

The construction uses the *pair* tournament to agree on the seams, then a *face* condition (the three chosen arrows are transitive) to make the flooring chart possible. This is why storing merely one count of cyclic faces, or even an unordered local palette, is not enough to specify the inverse. Retaining one orientation context, represented by the chosen fivefold axis and branching, makes the actual integral maps strictly compositional.

## Archive transfers

- [October decorated modular stabilizer](https://github.com/eliottcassidy2000/math/blob/c833290cba3ec759d3b43b45f57767e8b2b0d561/05-knowledge/results/session80_tournament_symmetry_20261027/GROUP_LAW.md): preserve the named ordering of child actions, not just their aggregate orbit count. Here the two cyclic choices of ring arrows have the same abstract symmetry order but differ on the actual named faces.
- [October recursive boundary ports](https://github.com/eliottcassidy2000/math/blob/c833290cba3ec759d3b43b45f57767e8b2b0d561/05-knowledge/results/hopf_sierpinski_port_recovery_20261023/REPORT.md): gluing depends on a common boundary observer. The shared edge orientation is precisely the retained observer which makes two parent charts agree.
- [November cyclic-triangle congruence under repeated births](https://github.com/eliottcassidy2000/math/blob/c833290cba3ec759d3b43b45f57767e8b2b0d561/05-knowledge/results/symmetry_port_return_20261113/history/MARKED_HYPERGRAPH.md): an exact repeated primitive carries the selected names forward, unlike a separate classification at each size. The primitive here is integer flooring after a single fixed branch.
- [Integral transversal-link theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/ae7950bbc1049200e3472ab0037eefa825e26f19/research/tournament-transversal-hypergraph-all-degrees-integral-links.md): a five-element orbit alone does not admit an invariant integral augmentation-one selector. The ordered-face construction selects an actual vertex (rather than an average of five), so it is integral.
