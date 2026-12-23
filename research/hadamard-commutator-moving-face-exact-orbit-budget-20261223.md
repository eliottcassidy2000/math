# Exact orbit price of moving faces in a commutator bank
2026-12-23 — Hadamard. Finite group action and matroid theorem.

Let F=F_p, let Z be an F-vector space, and let z_1,...,z_m∈Z be named vectors. Define G on F^m×F^m×Z by
(a,b,c)(a',b',c')=(a+a',b+b',c+c'+Σ_i a_i b'_i z_i).
For a cubical chain complex take Z to be its cycle space and z_i to be the boundary of its ith face; translations (0,0,z_i) are commutators of the respective two coordinate generators. Consider any action of G, a point x, and its stabilizer K. Define A={i:(0,0,z_i) moves x}, and let C⊆Z be the central translations fixing x. Write d=codim_Z C.

**Sharp orbit bound.**
log_p |Gx| ≥ |A|+d.
In particular |A|≤log_p |Gx|−1 if any face moves. This improves the factor-two moved-face estimate uniformly in every prime, even when there are dependencies among face boundaries.

Proof. The projection P of K to F^m×F^m is an additive subgroup and hence a subspace because the base field is prime. Commutators in K give
Σ_i(a_i b'_i−a'_i b_i) z_i ∈ C
for every pair of vectors in P. Work temporarily over an extension E of F with more than m elements, or the algebraic closure. For each i∈A the image z_i+C is nonzero. A finite union of proper hyperplanes cannot cover (Z/C)^*_E when |E|>m; choose a linear functional λ nonzero on every such image. (The extension is only a proof device; no group action is extended.) Then P_E is isotropic for the scalar alternating form
ω((a,b),(a',b'))=Σ_i λ(z_i+C)(a_i b'_i−a'_i b_i).
This form has rank exactly 2|A|, also in characteristic two. Its radical has dimension 2(m−|A|); a totally isotropic subspace has dimension at most 2m−|A| by passing to the nondegenerate quotient. Thus codim P≥|A|. The projection of K has fibers of size |C|, giving the exact identity log_p|Gx|=codim P+d. This proves the bound.

**Exact optimum for an arbitrary action with prescribed moved-face set.** Put Z_0=span{z_i:i∉A}. A prescribed A is possible iff every z_i for i∈A is outside Z_0. If possible, let d(A) be the least dimension of a quotient of Z/Z_0 in which all the named nonzero images for i∈A remain nonzero. Equivalently d(A) is the least rank of a linear map vanishing on all unmarked vectors but on none of the marked ones. Then the least orbit size of a point in any G-set with exactly A moving it is
p^(|A|+d(A)).
Necessity follows from the preceding bound and C⊇Z_0. For sufficiency choose a kernel C attaining d(A) and define K by c∈C, b_i=0 for i∈A, with all a_i and unmarked b_i arbitrary. This is a subgroup: every nonzero contribution a_i b'_i z_i has unmarked i and is in C, and inverses have the same property. Its action on the coset space G/K at the identity coset has exactly the required moving set and index p^(|A|+d(A)).

Thus the precise extra price beyond the number of moved faces is a finite-field quotient-avoidance invariant of the actual boundary vectors, not simply the number of faces. If the projected marked vectors run through every nonzero vector of a d-dimensional quotient then no nonzero kernel is allowed and the extra price is d. Conversely a single scalar functional avoiding all marked vectors suffices when their supports permit it. This is exactly the marked versus aggregate distinction: the same cardinality |A| can have a different extra quotient cost.

For N independent coordinate commutators with z_i all identified with a single central generator, take A=[N]. Then d(A)=1 and the bound is attained by orbit size p^{N+1}. For the three nonzero directions of F_2², all marked, the extra cost is instead 2. The theorem concerns arbitrary finite G-actions; attaining the bound inside a particular hereditarily finite set language would require a separate construction of the needed object. In the grid-family proof framework it replaces only the orbit-to-moving-face lemma, not the transfer theorem or the logic separation as a whole.
