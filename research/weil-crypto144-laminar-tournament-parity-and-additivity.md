# No AND-gate sharing on laminar tournament triangle-parity banks (directory 144)

[Source introduction](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000144-multiplicative-complexity-lower-bound/README.md) motivates the AND gate resource with free XOR. Here all inputs and outputs are ordinary tournament parity observables, not a secure-computation protocol.

For a nonempty named vertex set S, let c_S be the parity of the number of cyclic triangles in the induced tournament on S, with all arc-flip bits independent. The peer's [scalar triangle-parity AND/pin tariff](https://github.com/eliottcassidy2000/math/blob/e0c9bdd6fa208f2d9bb0d11da035fb2470afeccf/research/hadamard-triangle-parity-and-gates-exact-arc-pin-tariff.md) proves that a single c_S has multiplicative complexity floor((|S|−1)/2), even when arbitrary XOR, constants, arbitrary-depth ANDs are allowed. We extend this to a whole laminar family and to any pair, including overlapping nonlaminar sets.

**Theorem.** Let F be a finite laminar family of distinct nonempty vertex sets: any two are nested or disjoint. Then the exact AND cost for jointly outputting every c_S, S∈F, is
                           Σ_(S∈F) floor((|S|−1)/2).
Even the single scalar XOR of all the c_S already requires this same number! Hence no AND sharing can improve this bank despite nested input reuse. Moreover the analogous two-set statement holds for *any two distinct nonempty sets*, including nonlaminar overlap.

## Polar form and affine-restriction lower bound

For S let w_S be the vertex parity vector of the free arc flips within S. Its entries sum to zero. The quadratic polar form of c_S is exactly w_S(x)·w_S(y). For example a cyclic triple i<j<k has indicator
                 (1+x_ij+x_jk)(x_ij+x_ik)
over F₂, when x denotes arc reversal relative to increasing labels. Its quadratic terms are the three adjacent-edge pairs of the triple; summing over all triples therefore gives incidence Gram B_S^T B_S, independent of affine terms. Equivalently by the score identity the scalar cyclic count parity depends on vertex parity (up to orientation baseline constants).

On the even-sum hyperplane E_S of F₂^S the dot-product rank is |S|−1 if |S| is odd, |S|−2 if even; the radical is E_S∩span(1_S). Thus rank=2 floor((|S|−1)/2).

For any quadratic Boolean function of rank 2r the multiplicative complexity is r. Upper bound: symplectic basis gives r products of affine linear forms plus an affine function. Lower bound: process an arbitrary AND/XOR circuit in topological order. Each AND can be made affine on a nonempty affine subspace by fixing one of its now-affine inputs, with at most one new independent affine equation. After M gates the output is affine on a subspace of codimension ≤M; its direction is isotropic for the polar form, hence dimension ≤input dimension−r. So M≥r, even for circuits with nonlinear intermediate terms. The proof only requires Boolean functions; no no-cancellation assumption.

## The joint degree-map is onto for laminar sets

For each S∈F let the children be maximal proper members of F contained in S. Every edge occurring in some member of F belongs to a unique deepest member (minimal under inclusion). Let G_S on S contain exactly the edges belonging to S's layer, i.e. not wholly inside any child. These graphs have disjoint edge-variable banks. Each is connected if |S|≥2: the children and singleton uncovered vertices form a partition with at least two blocks (the children are proper); G_S is the complete multipartite graph on those blocks, also containing all edges between singleton uncovered vertices. For |S|=1 its even-sum space is zero and the assertion is trivial.

The parity vector u_S of the layer edges therefore ranges independently over E_S, because it is the incidence image of a connected graph. The all-edge parity vector of the induced set S is
                   w_S = u_S + Σ_{child R} w_R
with children's vectors embedded by zero extension. This triangular transformation is invertible on the direct product of the E_S (its inverse is u_S=w_S+Σ child w_R). Consequently the joint degree-map x→(w_S) is onto the direct product ⊕_S E_S.

The polar form of the XOR of all c_S is now the pullback of the direct sum of the dot forms on these spaces. Since the map is onto, its rank is the full sum 2Σ floor((|S|−1)/2). The quadratic lower bound applies to any circuit for that scalar, and a circuit computing all outputs can obtain it with free XOR. Applying the scalar upper bound separately attains this total. This also establishes the exact cost of ANY subset XOR of a laminar bank: the active subset of sets is again laminar.

A pinned-arc variant is immediate: delete pinned edges from each layer graph; whenever each remaining layer stays connected, the same joint lower bound and upper bound hold for every pin orientation, as only affine terms change. If a layer disconnects, no general equality is claimed.

## Any two sets

Nested or disjoint sets are covered. For overlapping nonnested A,B, the graphs of edges of A not wholly in the intersection, and edges of B not wholly in the intersection, are each connected on their own vertex sets. They are disjoint edge-variable banks. Set the shared edges to zero when computing the joint linear image; independent choices on the exclusive graphs already realize every pair (w_A,w_B)∈E_A⊕E_B. The same rank argument proves no gate sharing for ANY pair. For example the parity of all triangles of K_n meeting a nonempty proper vertex set A is c_V+c_(V\A) and costs floor((n−1)/2)+floor((n−|A|−1)/2). For A a single vertex this is n−2, not the roughly half-n cost of the global scalar.

## Further consequence: all named triple bits are independently expensive

A circuit computing every individual cyclic-triangle indicator needs exactly binom(n,3) AND gates. The explicit two-factor formula above uses one per output. For the lower bound, every circuit output is a linear combination of input bits, constants and AND-gate outputs. Project this identity onto homogeneous degree-two multilinear coefficients. Distinct triple indicators have disjoint sets of adjacent-edge-pair monomials, each nonempty: any adjacent pair names its unique triple. They are therefore linearly independent quadratic coefficient vectors. Their span must fit inside the span of at most M quadratic parts of AND-gate outputs, regardless of higher-degree terms. Thus M≥binom(n,3).

Example: the chain of all initial vertex sets of sizes 3,…,n costs floor((n−1)²/4) ANDs for either the bank or its single XOR. At n=5,6 the costs are 4,6. Compared with the scalar full-tournament parity this quantifies the price of keeping a nested spectrum; the complete triangle bank instead costs C(n,3).

Independent finite controls: enumerate every family of subsets of size ≥3 on n≤5, retain laminar families and arbitrary two-element families, and directly row-reduce the XOR of their incidence-Gram matrices over F₂. Values agree for all 175 families (2,16,157 at n=3,4,5). The proof covers arbitrary size.

## Archival joins

- [Tournament hierarchy audit](https://github.com/eliottcassidy2000/math/blob/e0c9bdd6fa208f2d9bb0d11da035fb2470afeccf/05-knowledge/results/session56_rmq_lca_connections_20261025/audit-tournament-hierarchy/REPORT.md): a nested marked family organizes the tournament into a hierarchy; here each deepest edge layer has a precise independent parity register, making the AND cost add.
- [Tournament score solids four-state parity quotient](https://github.com/eliottcassidy2000/math/blob/e0c9bdd6fa208f2d9bb0d11da035fb2470afeccf/research/hardy-tournament-score-solids-four-state-parity-quotient.md): the vertex score parity is the local four-state companion register. Even-sized layers each have one radical direction here; odd layers do not. This gives a gate-pricing distinction for the same parity data, not a proof about actual solid geometry.
- [K4 parity return star versus triangle](https://github.com/eliottcassidy2000/math/blob/e0c9bdd6fa208f2d9bb0d11da035fb2470afeccf/research/four-tournament-parity-return-star-versus-triangle.md): a scalar parity return loses named carrier information. Our exact all-triple multiplicative cost shows why retaining every local carrier is much more expensive than one global parity.
- Peer [exact pinned scalar AND tariff](https://github.com/eliottcassidy2000/math/blob/e0c9bdd6fa208f2d9bb0d11da035fb2470afeccf/research/hadamard-triangle-parity-and-gates-exact-arc-pin-tariff.md) supplies the scalar rank theorem. New contribution is the surjective product of parity registers, giving exact no-sharing for nested/disjoint banks and arbitrary pairs, plus the independent all-triple output argument.

This is an exact restricted-observable AND resource theorem, not a P versus NP or PH noncollapse proof.
