# The seven-label three-primary class does not have every threefold symmetry at the level of reads

The [Petersen and seven-label boundary comparison](https://github.com/eliottcassidy2000/math/blob/12436cb5ad40c2137bb7a7645db9900b7be974b4/research/m05-petersen-tournament-seam-code-and-seven-point-torsion-repair.md) gives one nonzero F₃ voltage class on the matching complex M₇. Every even label permutation preserves that class. But an invariant class does not always have an invariant edge-voltage representative. For the two possible order-three actions on seven labels the answers differ:

| rotation | class preserved? | invariant flat edge voltage representing nonzero class? |
| --- | --- | --- |
| one three-cycle (012) | yes | no |
| two three-cycles (012)(345) | yes | yes |

This is an obstruction to taking a **literal invariant mark**, not a question about the existence of the abstract cohomology class and not a claim about a four-dimensional gauge reduction.

## One moving triple: two fixed addresses block the gauge

Let α be the explicit F₃ cocycle in the earlier note. Set σ=(012). The pair vertices 34 and 35 are fixed. The marked path P=(34,01,35) is carried to σP=(34,12,35); both are legal disjointness paths. Their difference is a closed walk. Reading the two paths with the published voltage gives α(P)−α(σP)=2 in F₃. This is invariant under coboundary because the two endpoints coincide. If α had an invariant representative, the two path totals would agree. Thus the nonzero return cannot descend as an invariant voltage, even though σ itself acts trivially on its cohomology class.

The full same-slice criterion is useful. For any α whose class is invariant, write σ*α−α=dφ. Attempt to choose a vertex gauge f so that α+d f is invariant. It is necessary and sufficient to solve f(σv)−f(v)=−φ(v)+c for one global scalar c. Thus every fixed vertex must have the same φ, and the three values of φ on any free orbit must sum to zero. One may not average over σ in characteristic three. In this example it is the *fixed-vertex values*, not a relation on an orbit of three movable vertices, that fail to match.

## Two moving triples: a filled triangle pays the norm relation

Let σ=(012)(345). There is only one fixed label and hence no fixed pair vertex. For the same φ, its norm Nφ=φ+σ*φ+σ²*φ is constant on vertices, since its coboundary is the telescoping total σ³*α−α=0. If P goes from v to σv and S_i denotes α(σ^iP), then this constant is S₀+S₁+S₂ in F₃: use dφ=σ*α−α first on P and then on σP, and add the resulting identities. Take v=03 and P its edge to 14. The rotated vertices are 03,14,25; they are pairwise disjoint, so their triangle is filled in M₇ and S₀+S₁+S₂=0. The norm relation holds everywhere. Every pair vertex is on a free three-orbit, so one can solve f(σv)−f(v)=−φ(v) separately along each orbit, with one arbitrary starting gauge. The resulting representative is invariant and cohomologous to α.

For comparison, the binary Petersen reduction by a three-cycle admits averaging because 3 is a unit in F₂. It therefore does not exhibit this representative-level obstruction. The two cases quantify which mark is lost if one treats threefold symmetry as a sign-insensitive projection. A coordinate model that retains *only* the invariant representative would lose the entire three-primary class for one moving triple, and recover it for two. No fact about the monopole or Khovanov constructions is inferred from this finite computation.

## What an actual three-sheet lift does at the fixed addresses

For one moving triple it is possible to lift the rotation to the three-sheet voltage cover; what fails is a simultaneous gauge making all fixed comparison addresses stay on their own sheet. Label a cover vertex (v,t) with t in F₃ and put its lifted edge from (v,t) to (w,t+α(v,w)). The identity σ*α−α=dφ makes (v,t)↦(σv,t+φ(v)) a cover automorphism. Its cube is the identity: the norm φ is constant and vanishes at a fixed vertex, where it is 3φ.

The fixed pair vertices are the six pairs on the four spectator labels. Their fixed subgraph has three components, the three complementary matchings, and φ is constant on each component (the fixed edge forces dφ=0 there). These three constants are pairwise distinct. To see why, permute the four spectators by a transposition τ. It commutes with σ, acts on α in cohomology by −1, and exchanges two matching components while fixing the other. Writing τ*α=−α+dψ gives τ*φ=−φ+(σ*−1)ψ+constant; the ψ term vanishes at the fixed vertices. If the three values are a,b,c with c on the fixed component, this implies a+b=2c, i.e. their sum is zero in F₃. The fixed-path example shows they are not all equal. Over F₃ a nonconstant triple of sum zero has all three values distinct. Thus any choice of lifted generator, differing by one global deck translation, fixes the sheets over **exactly one** fixed component, and cyclically moves them over the other two. Invariance of the cohomology class, existence of a lift of the symmetry, and the ability to choose an invariant representative are three different tests.
