# Triangle masks can hide torsion of any prescribed order

The [tetrahedral three-mask test](https://github.com/eliottcassidy2000/math/blob/85a9269cab653472b8f1400252b71a2adf6ba549/research/nemenyi-gilbreath-three-mask-holonomy-smith-obstruction.md) detects order-two torsion. A closed surface cannot replace that 2 by an arbitrary prescribed integer. A triangulated mapping cone can.

For each m≥2, there is a simple graph with 9m distinct triangular masks. Every proper subset of their regular-palette success bits is jointly independent for every finite group Γ. Writing N=|Γ|, the full intersection has probability
```
N^(−9m) · #{g∈Γ : g^m=1}.
```
Consequently all 9m bits are jointly independent exactly when gcd(m,N)=1. In the abelian formulation the full rank is 9m and the only nonunit Smith entry is m. This differs from a cycle of parallel-path masks, where the dependence comes from a missing rational rank and does not disappear over coprime palettes.

## An explicit simple triangular carrier

Use three base vertices b₀,b₁,b₂ in a cycle, top vertices t₀,…,t_(3m−1) in a cycle, and a cap vertex v. For i mod 3m use j=i mod 3 and include exactly the three triangles
```
(bⱼ,bⱼ₊₁,tᵢ₊₁),   (bⱼ,tᵢ₊₁,tᵢ),   (v,tᵢ,tᵢ₊₁).
```
The index on b is mod 3. Distinct triangles are simplices in a simple graph, so two masks share at most an edge. The strip triangles are the mapping cylinder of the degree-m map from the top cycle to the base cycle. The cap fills the top circle by a disk. Thus the resulting two-complex has fundamental group ⟨g | g^m=1⟩. Equivalently, before identifying the 3m successive bottom edges onto the three base edges, the same triangles form an ordinary triangulated disk around one boundary cycle. Its face adjacency along nonboundary edges is connected.

To see that all proper subsets are independent, start from any omitted face and traverse the dual adjacency in this disk. Whenever a retained face is reached from a removed face, the intervening nonboundary edge lies in only that retained face; boundary identifications do not identify this edge with any other. Remove that face (other omitted faces can simply be skipped or used as further starting points). Conditioning on all other edge labels, the triangle equation succeeds with probability exactly 1/N, since it uniquely specifies the free edge, even in a noncommutative group. Induction gives joint success probability N^(−|S|) for any proper subset S. Inclusion–exclusion gives the whole proper-subset bit law.

For the entire complex, use a spanning tree to gauge the graph labels. The V=3m+4 vertices and E=12m+3 edges leave E−V+1=9m independent uniform labels. The success condition on all faces gives precisely the assignments defining a homomorphism from the presented fundamental group to Γ, so the claimed probability follows. For abelian palettes the integral quotient is cyclic of order m, proving the Smith assertion. Cauchy's theorem applied to a prime common divisor of m and N proves the dependence criterion; the converse follows by Lagrange's theorem and inclusion–exclusion.

Subdividing a face by one internal vertex adds two triangle masks without changing the fundamental group or the free-edge proof. Thus the first detectable dependence can be delayed to arbitrarily high order while keeping the torsion index fixed. This is only the finite palette model; it does not assert that an actual prime window carries these masks.

## Finite replay

For m=2,…,8, form the signed face-edge boundary matrix by entering +1 along an increasing named edge and −1 against it. Over primes 2,3,5,7,11, row reduction gives rank 9m−1 when the field characteristic divides m, and 9m otherwise. After deleting any one row the rank is 9m−1 in all cases. This is 1,610 rank checks including the undeleted matrices.
