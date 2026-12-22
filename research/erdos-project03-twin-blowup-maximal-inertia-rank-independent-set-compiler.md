# Project 03: twin-blowup maximal inertia rank and an independent-set field compiler
2026-12-22. Finite multiquadratic model, not global shtuka or a complexity-class separation.

Extends [Heraclitus complete multipartite census](https://github.com/eliottcassidy2000/absolute-shtuka/blob/e138a7870de485d06b1c2c4a2c6a364686d612c4/research/heraclitus-project03-residue-power-gate-and-complete-multipartite-decomposition-census.md) and [Parmenides Legendre row model](https://github.com/eliottcassidy2000/math/blob/1765ea94cbabcc70e04fb545fc930e1635fece91/research/project03-fixed-discriminant-decomposition-legendre-forest-collapse.md). The new conclusion is that arbitrary independent-set counts are literally maximal-degree field counts at a fixed discriminant.

## 1. Mixed twin blowup
Let B be a symmetric h×h binary matrix. Replace quotient vertex i by n_i>=2 named vertices (total n), independent if B_ii=0 and a clique if B_ii=1; all cross edges present exactly when B_ij=1. Realize the resulting simple graph as the Legendre nonsquare graph of distinct primes all 1 mod4 by iterative CRT and Dirichlet, as in the peer's construction; exact prime magnitudes irrelevant. Assign each prime nonzero v in F_2^r, spanning globally. This is the radicand parity matrix for a 2^r-degree multiquadratic field. For fixed r, discriminant is (product of all named primes)^(2^(r-1)), all named primes have nonzero inertia. Their decomposition groups equal inertia exactly when the neighbor XOR at each vertex v is 0 or v.

Let S_i be the XOR of its module and y_i=(BS)_i. For a vertex in module i its neighbor XOR is y_i+B_ii v. Thus the same local test says y_i in {0,v}, independent of the internal clique flag. Classify every module as uniquely free if y_i=0 or rigid if y_i nonzero. In rigid i every v=y_i, implying S_i=(n_i mod2)y_i. In free i the only condition is that its nonzero vectors sum to S_i and y_i=0.

Fix the rigid set R, complement F. In the h×h quotient define K_R by rows B_i on F and e_i+(n_i mod2)B_i on R. Its kernel parametrizes module XORs; actual assignments must satisfy y_i!=0 on R and v!=0 everywhere. Each free module contributes n_i-1 independent internal vector slots before these nonzero restrictions. Thus the solution-column space (prior to row nonzero tests) has dimension
 d_R = nullity K_R + sum_{i in F}(n_i-1).
Any field in this branch has rank <=d_R. With R empty, d_0=n-rank B and full support is automatic: an internal pair of 1s in any chosen module gives a kernel vector nonzero at each of its chosen vertices. Therefore the full kernel realizes a rank d_0 field, uniquely up to basis change.

Changing |R| matrix rows changes rank by at most |R|. Consequently
 d_R <= d_0 - sum_{i in R}(n_i-2).
**Exact maximum field rank = n-rank B** for every such blowup. In particular every size>=3 module is necessarily free at maximum rank. No restriction on B's singularity or the parity of the larger modules.

## 2. Top-rank multiplicity via exact principal deletion
Let J be the doubleton modules. For R subset J, K_R replaces B_i by e_i on R. It reaches d_0 iff rank K_R=rank B-|R|. Writing B_F for its full-width surviving rows, rank B_F>=rank B-|R| and rank K_R>=rank B_F. Equality is thus equivalent to B_R independent modulo row span B_F and e_i in row span B_F for all i in R.

Symmetry yields the equivalent principal deletion condition
 rank B[F,F] = rank B - 2|R|.
In one direction, erasing columns R kills exactly |R| independent coordinate vectors e_i in the surviving row span. In the other, deleting |R| rows and then |R| columns can lower rank by at most |R| each, so equality forces both to attain these drops; the second drop means the entire coordinate subspace on R is contained in row span B_F. Thus the conditions are equivalent.

Every tied branch is realizable: its free modules have unrestricted pair perturbations for full support and the rigid y_i=B_i S is not identically zero on ker K_R since B_i lies outside row span B_F = row span K_R. All individual row functionals are nonzero on the full solution-column space. Taking a basis gives a spanning nonzero assignment. Conversely no other maximum-rank field can occur; each tied branch has one full-dimensional column space, hence one distinct field (basis changes are precisely GL_r). Different R are distinguished by the named y_i on the field, not only by rank.

So the exact number of top-rank fields is
 # {R subset J : rank B[F,F] = rank B - 2|R|}.
For B invertible this simplifies to rank((B^(-1))[R,R])=0: extend any x in ker B[F,F] by zero on R, then Bx is supported on R, and its image under B^(-1) has zero R-coordinate iff the R principal block annihilates it. The nullity of B[F,F] equals the nullity of (B^(-1))[R,R], a special case of the [complementary nullity theorem](https://epubs.siam.org/doi/10.1137/S0036144503434381).

## 3. Compile arbitrary independent-set counts
Take any simple t-vertex graph with binary adjacency C. Use the invertible alternating matrix
 B^(-1) = [[C,I],[I,0]],  B = [[0,I],[I,C]].
Make the first t modules doubletons, the last t modules tripletons, all independent (zero diagonal). Total 5t named primes, maximal rank 3t and degree 2^(3t). The top-rank fields are exactly the independent sets of the ORIGINAL graph C: in the allowed R block, the inverse principal matrix is C[R,R], zero iff R is independent. All these fields have the same discriminant and all named decomposition groups are inertia only. In fact if J=all doubletons and B invertible alternating, its inverse is alternating and the top multiplicity is the number of independent sets of the inverse support graph. Examples: empty C gives 2^t; complete C gives t+1; path gives F_(t+2); a cycle gives F_(t-1)+F_(t+1). The construction is linear-size in the number of named prime positions and polynomial in the binary quotient input. Counting independent sets is classically #P-complete (see [Valiant's enumeration paper](https://epubs.siam.org/doi/10.1137/0208032)); we claim the reduction at the Legendre graph level, NOT a polynomial-in-bit-length deterministic algorithm to find all explicit primes satisfying the graph.

This is an arithmetic realization of a computational counting budget: maximal rank itself is elementary linear algebra, but multiplicity can retain arbitrary graph constraints. It is distinct from the question of PH noncollapse or ordinary automorphism-tower halting.

## 4. All-rank formula for arbitrary blowup (optional)
For Q=2^r and U subset F marking the free parts with zero XOR, multiply the local factors A_(n_i)(Q) for i in U and B_(n_i)(Q) for i in F\U from the peer's nonzero-word count. On ker K_R, require S_i=0 for i in U, S_i!=0 for i in F\U, and B_i S!=0 for i in R. These are zero/nonzero linear forms on each independent coordinate, so inclusion-exclusion counts the admissible quotient assignments by a finite sum of Q^(h-rank M), M the augmented equation matrix. Multiply the free-part factors, sum over U,R; then Gaussian inversion and GL quotient recover the exact number of fields of each rank. This is a named quotient generalization of the complete multipartite formula; no search over prime magnitudes.

## 5. Exact verification
1,065,508 (B,R) pairs tested across every symmetric binary matrix of orders h<=5, including loops on the quotient. Verified maximal per-row drop iff the principal deletion formula, and the nonzero rigid functional on the quotient kernel in every tied branch.
Independently checked every symmetric quotient of orders 1..3 and every 2/3 size pattern (548 distinct cases). Built the full expanded graph adjacency A, enumerated every binary diagonal E, and accepted ker(A+diag E) exactly if every coordinate functional is nonzero. Computed maximal rank and number of maximum kernels directly and compared to the quotient theorem; all 548 matched (1117 branches inspected as candidate maxima/records).

## Three archived routes
- [September Collatz periodic edits as expanding-cycle feedback sets](https://github.com/eliottcassidy2000/math/commit/0018027344be54495adb86f6d08b3741d574384b): a dynamical certificate count becomes a named graph-subset count, not a scalar density. Here the subset is the rigid doubleton set.
- [July exact additive relation spectrum](https://github.com/eliottcassidy2000/math/commit/f2f287073bf7833f1c3f3302146f96c8696e9608): distinguish an apparently independent main term from the actual collision/constraint lattice. Here independent-set restrictions are on the inverse support, not the original graph.
- [Critical inverse graph and cofactor sidecar](https://github.com/eliottcassidy2000/math/commit/570e50520eac08027916eb7b3445073eb53a8653): keep inverse/elimination sidecar distinct from the original carrier. Here complementary nullity exactly recovers the missing sidecar; no identification with a Keller cofactor.

No claim about the existence of a global absolute shtuka or a numbered Erdős conjecture. This is an exact finite arithmetic tensor-geometry model.
