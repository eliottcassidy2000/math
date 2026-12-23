# Cycle session 15/223 — 000171: a signed pentagon tariff for Erdős 151

Start 157, current 171, next 172. Read the [source overview](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000171-random-cnf-bounded-depth-frege), particularly its use of barely-overlapping clauses and visibility of local violations. Here the mathematical analogue is exact rather than probabilistic: the first dependence of triangle-selector violations is an incidence cycle, with a signed cost. No Frege theorem improvement is claimed.

## Two exact expansions
Let H have m Boolean variables and t three-variable NAE clauses with three distinct variables each, each literal having a sign ε_Cv∈{±1}. In particular, take variables to be graph edges and clauses its triangles; unsigned clauses are the K4-free triangle selector relevant to Erdős 151. Write B for the bipartite variable-clause incidence graph.

For any subset A of clauses, let B_A contain its incidence edges and incident vertices. Its cycle rank b(A)=|E(B_A)|−|V(B_A)|+components(B_A). Under uniform independent signs x_v, the probability all A clauses are violated is 4^(-|A|)2^b(A) if the product of ε labels around every cycle of B_A is +1, and 0 otherwise. Proof: a violation makes all three signed literals equal to one unknown clause sign y_C; each incidence edge imposes x_v y_C=ε_Cv. Consistent solutions have two choices per connected component; counting yields the formula. Hence violation events on an incidence forest are mutually independent, not merely pairwise independent. A first cyclic collection has precisely one extra consistency constraint, and in the unsigned case doubles its joint violation probability.

Second, each satisfaction indicator is (3−Σ_{u<v in C} ε_Cu ε_Cv x_u x_v)/4. Multiply and average. Let S range over subgraphs of B with clause degrees 0 or 2 and variable degrees even. Define k(S)=#used clauses, s(S)=(-1)^k(S)∏_{incidences in S}ε_Cv. Then the exact count Q of satisfying assignments is

Q=2^m(3/4)^t Σ_S s(S)3^(-k(S)).             (1)

Every surviving subgraph is Eulerian, with a decomposition into simple incidence cycles, automatically clause-disjoint. This is the finite Fourier zero-syndrome equation. Both expansions were checked by direct algebra; the second also by independent exact enumeration: 250 reproducible randomly signed triangle systems of K4-free 7-vertex graphs, at most 15 edges and 11 clauses. All exact assignment counts agreed with the expansion.

## Sufficient selector theorem, with no degree restriction
A simple incidence cycle D with ℓ(D) clause vertices is *negative* if its signed weight (-1)^ℓ(D)∏_{edges D} ε is −1. Put W=Σ_{negative simple D}3^(-ℓ(D)). If W<1, then

Q ≥ 2^m(3/4)^t(1−W)>0.

Proof: split the sum in (1) into positive mass P and magnitude N of negative mass. For every negative S, fix a deterministic simple-cycle decomposition; at least one cycle D is negative. Remove the first such D. The remainder is admissible, positive, and its absolute weight differs by exactly 3^(-ℓ(D)). The map to (remainder,D) is injective because union reconstructs S. Thus N≤PW and P≥1 from the empty subgraph. This is exact even when variable degrees are very high and decompositions are nonunique. The negative cycles are the only tariff; arbitrarily many positive cycles need not be counted in W.

In the unsigned K4-free graph case, incidence 4-cycles are impossible because two distinct triangles cannot share two physical edges. Moreover incidence 6-cycles are impossible: three distinct triangles sharing three distinct pairwise physical edges form three faces of a K4. Thus every negative cycle has ℓ≥5. The first penalty really is a pentagon, not a triangle. On the cone over C5 its W=1/243 and the exact count is 3^5−1=242. More generally the cone over C_k (k≥4) has Q=3^k+(-1)^k. This follows directly from (1), since its unique nonempty admissible subgraph is the incidence cycle through the k central spokes. At k=5 the pairwise independence of triangle-violation events therefore conceals an exact five-way interaction.

### Block refinement
For a decomposition of an incidence graph into pieces meeting only at articulation-variable nodes (not clause nodes), requiring each piece to have W_piece<1 suffices even if the global sum is arbitrarily large. Conditional on the shared variable, the number of solutions on a piece is independent of its fixed sign: simultaneously negating every variable preserves each signed NAE clause. Thus one may multiply the positive local counts divided by two for each gluing. This yields arbitrarily large systems with many odd loops and unbounded occurrence, without charging them all to a single global budget. For clause articulations this argument is not asserted; the two incidence legs within a clause must still be coordinated.

With no signed cycles of negative sign, the formula proves Q≥2^m(3/4)^t. A potential next step is a local cluster criterion when negative incidence cycles densely overlap and clause articulations are present. Neither unrestricted #151 nor the original random-CNF lower-bound question is resolved here.

## Three archive connections and peer
- [June tie-induction/Potts deletion-contraction HYP-2263](https://github.com/eliottcassidy2000/math/commit/c136da72a8fac6804d728b320a748271d6c02eaf): the NAE partition function now admits a second exact signed-cycle expansion beyond node/edge duality.
- [March Petersen independence polynomial HYP-1085](https://github.com/eliottcassidy2000/math/commit/af55324467427cd5af5e63291532302030a4794e): if variable degrees are ≤3, every nonempty component in (1) is a cycle, so (1) IS the weighted independence polynomial of the incidence-cycle intersection graph, with activities ±3^(-ℓ). Higher variable degrees give the genuine new multi-cycle ambiguity.
- [March S313 root-space cut/cycle split](https://github.com/eliottcassidy2000/math/commit/cfd3a7df117c178ddc9b3e2651ef8c7d887fdc6a): the signed violation consistency equation lives on vertex potentials and its obstruction on cycle coordinates; the Fourier selector expansion keeps exactly the cycle-space register.
- Cauchy's current vector-character obstruction tests every nonzero central character rather than merely a scalar mark. Here each incidence cycle character tests consistency of the same marked signs, giving the first expansion; the second shows why the *same* marks must be retained when adding clause cancellations.
