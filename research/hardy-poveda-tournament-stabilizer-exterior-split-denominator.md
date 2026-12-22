# Tournament stabilizers and exact split-denominator bounds in the simplex exterior complex

This extends [Lagrange's Poveda-inspired exterior retraction theorem](https://github.com/eliottcassidy2000/math/commit/55a14b8cbe007082c07f9f3652e962e088972662). It is a finite comparison calculation, not a theorem about absolute shtukas or the set-theoretic Ultimate-L claim.

Let a finite group G act on an n-point set. Over Z let C_k=Λ^k Z^n, ∂ be contraction by the functional ε(e_i)=1, and Z_k=ker ∂. For 1≤k<n the denominator ideal consists of all integer c for which there is a G-equivariant map P:C_k→Z_k with P|Z_k=c id. Write d_j for the gcd of the cardinalities of all G-orbits on j-element subsets (unsigned subset labels).

**Theorem.**
* Every multiple of d_1 admits such a retraction in every degree.
* Every admissible c satisfies d_k | c binom(n−1,k).
* In degree 1 and degree n−1 the ideal is exactly d_1 Z.
* For any group action transitive on n=p^a points, the denominator must be divisible by p^{a−min(a,v_p(k))}, and for p∤k it is exactly p^a. In particular the degree-two circulation/score split has exact cost n for every odd prime-power vertex-transitive tournament, and every k not divisible by its underlying prime has that same exact cost.

Proof: choose an invariant integral vector u with ε(u)=d_1 by taking integer combinations of vertex-orbit sums (Bézout). The exterior operator
\[
P=d_1 I-u\wedge\partial
\]
has image in Z_k by the standard contraction identity and restricts to d_1I on Z_k. This proves upper bound. For lower bound compose P with inclusion i. The integer trace of iP equals the trace of Pi=cI_Z, namely c·binom(n−1,k). Equivariance forces the diagonal entries of iP in the signed subset basis to be constant on each unsigned orbit (the signs cancel in conjugation). Their sum is divisible by d_k. This argument is integral and does not depend on semisimplicity.

At k=1 the condition from trace is d_1 | c(n−1), and d_1|n, so d_1|c. At k=n−1 the complement map identifies subset orbits with vertex orbits and rank Z_k=1, again d_1|c.

For transitive G, double count labeled incidences within each k-subset orbit O. Every vertex lies in exactly |O|k/n members, hence n|k|O|, so n/gcd(n,k) divides d_k. If n=p^a, binom(n−1,k) is prime to p: in F_p, (1+t)^(p^a−1)=(1+t^(p^a))/(1+t)=Σ_{j=0}^{p^a−1}(−t)^j. The trace divisibility now gives the asserted lower denominator, exact when p does not divide k. (Degrees divisible by p may have a gap between lower and upper bounds; not claimed exact.)

## Actual tournaments reverse the binary obstruction

Every automorphism group of a finite tournament has odd order. Otherwise Cauchy's theorem supplies an involution, and that involution has a swapped pair of vertices. It would reverse their directed edge, impossible. Consequently every vertex orbit has odd size and d_1 is odd. Over F₂, or any characteristic not dividing d_1, the invariant-vector formula divides by d_1 and gives an actual equivariant projection in all degrees, including even n.

This is the precise distinction between the *full relabeling* S_n obstruction (even n fails binary splitting) and the stabilizer of one tournament (binary splitting always works). No need to mark a single vertex inside that stabilizer; the choice of any vertex orbit, or a Bézout combination, is enough. For odd prime-power regular tournaments, the p-adic cost instead survives: Paley(27) has exact 27 in degrees not divisible by three (e.g. 1,2,4,5), and a vertex-transitive order125 tournament has exact 125 in degrees not divisible by five. The proof uses actual orbit cardinalities, not a shared numerical echo.

## Relation to the new paper
The manuscript's genuine surjective factor map uses an actual decoder in the target model. Here full ordinary rank does not by itself give an integral equivariant decoder; the trace witness extracts divisibility of the denominator at the actual symmetry group. This is a finite analogue in the precise sense stated, not a transfer of the large-cardinal theorem.

Archive mechanisms: [Mostowski finite-support DLO internal bijections](https://github.com/eliottcassidy2000/math/commit/c16adbc79c0150e75aee0f08ecf10e3b55172c7e) distinguish actual available symmetry from external symmetry; [S671 endpoint half-filter A000568](https://github.com/eliottcassidy2000/math/commit/ff382c3eec7b1ba066743124e3d1d0ca986a0647) retains the marked deletion address; [regular marked tournament/Hadamard bridge](https://github.com/eliottcassidy2000/math/commit/28aea3bab220d9f76689dd8d4831fb5fd5281ed2) distinguishes actual matrix transport from a raw score profile. See also the old [quaternion exterior cutoff](https://github.com/eliottcassidy2000/math/blob/63d5c908268a05b5e2bac4ccb6f87e284ae10f61/research/hardy-tournament-exterior-face-dyadic-connecting-cutoff.md).

Next meaningful problem: determine ideals for p-divisible k in regular p-power action using the actual signed subset-stabilizer modules, not averaging by the whole automorphism group.
