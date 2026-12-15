# Quadratically many face charts can be minimally incompatible

[Gu's Open Coloring Axiom manuscript](https://github.com/FireflySentinel/open-coloring-axiom/blob/009f77418682b7d9e41101015cd3600dbeb1223f/paper/oca.pdf), Observation 2.1, encodes open graph adjacency by an opposite pair of values at one partial-name coordinate. For a shared tournament orientation with separately switchable local charts, [the tetrahedron and bipyramids](https://github.com/eliottcassidy2000/math/blob/294850ae8544d98eee45aa1c5c15517b1bab21ce/research/ramanujan_oca_tournament_switch_gluing_unbounded_arity.md) show that this pairwise test misses higher-arity obstructions. The maximum arity can grow quadratically in the number of labeled vertices, and the construction works for signed mixed-precision triangle reads as well.

## Two Latin squares on one edge bank

For any m>=2 use three vertex parts A_i,B_j,C_k with indices in Z/m. Use exactly these 2m² triangular faces:
```
F⁺(i,j) = (A_i,B_j,C_(i+j))
F⁻(i,j) = (A_i,B_j,C_(i+j+1)).
```
Every tripartite edge lies in one face of each type. Orient the plus faces in order A,B,C and the minus faces oppositely. Each edge then contributes with opposite signs in its two incident faces. The dual graph is connected: through the shared AB edge go from plus(i,j) to minus(i,j); through a shared BC or AC edge go from that minus face to plus(i+1,j) or plus(i,j+1). The shifts generate the full toroidal address grid. Equivalently, the signed face-versus-edge matrix is the oriented incidence matrix of one connected dual graph, with rows as faces and columns as edges.

Over the integers, the image of that matrix is the set of face values whose sum is zero. A dual spanning tree routes any such values: repeatedly solve the flow at a leaf, move its remaining charge to the parent, and the root then has total zero. The statement holds over any abelian group. Consequently every proper subset of face values is arbitrary, because one omitted value can absorb the entire sum. Over F₂ mark exactly one face odd and all other faces even. All proper subfamilies admit a common orientation with a separate switch for each triangle; the full family does not. There are 2m² essential face charts on just 3m vertices.

For the surface interpretation, the link at each vertex alternates two matchings offset by one, hence is a single cycle of length 2m. The face system is a closed orientable triangulated surface with Euler characteristic 3m−m², hence genus (m−1)(m−2)/2. The binary relation above is its fundamental two-cycle. The complete ambient graph may carry arbitrary extra edges; they do not enter any face chart.

## Exact mixed-depth cost

Give face f a signed residue r_f modulo q_f. For the indicated face orientations the condition for simultaneous realization by integer edge labels is precisely
```
sum_f r_f = 0 mod gcd_f(q_f).
```
The sum of arbitrary integer lifts can be changed by any multiple of that gcd, and no other change is possible. Once it has been made zero, the dual tree gives the shared edge witness. Each proper subfamily remains freely realizable. Among all tuples, exactly a fraction 1/gcd_f(q_f) glue. For p-power moduli with all depths positive, the first missing condition is at the shallowest depth, not an independent failure of every face. This is the same registered-edge comparison at all depths.

There is also a universal quadratic ceiling on the minimal arity of any binary inconsistent bank of single triangle charts: triangle vectors on N vertices live in a space of dimension binom(N−1,2), and a minimal inconsistent family is a circuit, so it has at most binom(N−1,2)+1 rows. Taking m=floor(N/3) gives a matching quadratic order from below. The checks for m=2 through 26 used all 12,400 faces to verify the opposite edge signs and dual connectivity. This is a finite quantitative limitation of a pair-conflict model, not a consequence of or counterexample to the forcing theorem.
