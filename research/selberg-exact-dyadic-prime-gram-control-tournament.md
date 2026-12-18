# Exact prime-window Gram control in the attached Gu construction
     
**Scope.** This is a deduction from Proposition 4.2 and its proof in Qiyuan (Alex) Gu, *Counterexamples to Selberg’s orthogonality conjectures*, the [seminar attachment](https://maithindustries.slack.com/archives/C0CR5PHT4LR/p1797609995861579). It is separate from [Bodi Shaibat, *Real degrees in the Selberg class*](https://hexagonmath.org/2612.03803v1), which proposes a nonintegral construction. The paper carrying the same number on arXiv is unrelated. No specialist verification of either manuscript is asserted here. The deduction does not apply to automorphic representations.

Shaibat §§3–4 distinguish continuous cell averages from exact named integer samples, and the reconstruction operator norm from its action on a single prime. Gu §§4.1–4.3 furnish a concrete analogue with a strong interpolation theorem. We use a second, smaller contraction: tune the marked prime samples until the *total* window Gram data agree exactly, instead of accepting an unspecified contribution from the repair primes.

## The theorem
     
Fix r≥1 and a finite prime cutoff P. There is b_r>0 such that for any 0<a≤b≤b_r and any sequence of real symmetric target matrices T_j with aI≼T_j≼bI, one can construct r real-coefficient entire Selberg-class functions F_i of degree 101 and a common completed functional equation, on the attached proposition, such that
     
    G_j(i,t) = sum_{2^j ≤ p < 2^(j+1)} a_{F_i}(p) a_{F_t}(p)/p = T_j(i,t)
     
for every sufficiently large j. Every a_{F_i}(p) is zero for p≤P. The norm bounds on the reconstruction prime coefficients stay those of the paper. The target can change arbitrarily from shell to shell. There is no claim about G_j at small j.
     
## Construction and proof

Take common L sufficiently large for Proposition 4.2, with Y=L^(101/2)>P. Let S_j be the selected primes of the jth dyadic shell from Gu §4, and B the repair primes. Give the selected primes cyclic labels ℓ=1,...,r in increasing order. The weight of each color is
     
    w_{j,ℓ} = sum_{p of color ℓ in S_j} (log p)^40/p .
     
Each color's partial count differs from 1/r of all selected primes by at most one. Partial summation, using eventual decrease of (log p)^40/p, gives
     
    w_{j,ℓ} = (sum_ℓ w_{j,ℓ})/r + O(j^40 2^(-j)).
     
By the per-shell expansion in Gu's Lemma 4.1, the total tends to (log 2)^40. Take b_r=(log 2)^40/(4r) and start j so large that w_{j,ℓ}≥2b_r and the whole shell lies above Y. On each such shell allow parameter matrices A_j∈[aI/2,bI]. Let the vector of prescribed coefficients on a color ℓ prime be
     
    v(p) = (log p)^20 · A_j^(1/2)e_ℓ / sqrt(w_{j,ℓ}).
     
Prescribe zero to the remaining marked primes. Coordinates are within the admissible envelope of Proposition 4.2 since ||A_j^(1/2)e_ℓ||²≤b. The selected-prime contribution to G_j is **exactly A_j**.
     
We need one stability consequence of the proof of Proposition 4.2. Write α for the prescribed prime sequence and c(α) for its unique repair sequence. On the normalized input sup norms α/(log p)^20 and c·(log p)^3, the proof's estimate (19) holds also when α changes: telescope the squarefree product one factor at a time. On a product of m distinct primes this costs at most m·2^(−m) times the envelope u(n) times the maximum of the two input differences. At a marked prime this bound also holds with m=1. At the unit and at repair primes the difference of z vanishes. Thus, with η_L<1 the bound in Gu's (20), its fixed-point relation gives the bound
     
    ||c(α)−c(α')|| ≤ η_L/(1−η_L) · ||α−α'|| .
     
Indeed, if the left side exceeds the prescribed difference, the maximum form of the telescoping estimate would imply it is no more than η_L times itself. The displayed bound also follows by replacing maximum with sum.
     
The positive square root on [aI/2,bI] is uniformly Lipschitz in the operator norm: for U=A^(1/2), V=D^(1/2), write U(U−V)+(U−V)V=A−D and invert by integrating exp(−tU)(A−D)exp(−tV) in t. Thus the marked α and the repair c are Lipschitz in the sup norm on the matrix sequence A, with constants depending on a,r,L but not j. Let R_j(A) be the Gram contribution from B. Each is positive semidefinite, and, since |c_i(p)|≤(log p)^−3, both its size and its Lipschitz constant are bounded by fixed multiples of
     
    sum_{2^j ≤ n < 2^(j+1)} 1/[n(log n)^6] = O(j^−6).
     
This uses only the ordinary integer sum, with the rank fixed. Consequently A↦(T_j−R_j(A))_j takes the closed sup-norm product [aI/2,bI] into itself (subtract a positive semidefinite correction of norm at most a/2) and is a contraction once the starting shell is late enough. At the fixed point the complete shell Gram is A_j+R_j(A)=T_j. This proves the theorem.

## Tournament test and limitation
     
For a named tournament of order m≥2, let S be its real skew sign matrix. A two-register test uses r=2m and the uniformly positive target
     
    T = c · [[I, εS], [−εS, I]],
    ε=1/[2(m−1)].
     
This is symmetric, with all eigenvalues between c/2 and 3c/2 by ||S||≤m−1 (row and column absolute-sum bounds). Take c small. Same-register correlations are exactly orthogonal with equal positive diagonal in every late shell. Cross-register antisymmetrization gives the full directed tournament and can even choose a different tournament in every late shell. Separate one-register summaries do not see those arrows. For a single register the theorem likewise makes every shell diagonal positive constant and prime energy ≍log x; any Euler model with uniformly bounded local degree and unit-modulus Satake parameters outside a finite set would have energy O(log log x), by |a(p)| at most the local degree. Thus the formal axioms of this construction do not give that arithmetic filter. This is not a counterexample to generalized Ramanujan for automorphic GL_n, and no family is asserted primitive.
     
Archive inputs: [Farey/Mandelbrot addresses](https://github.com/eliottcassidy2000/math/commit/836cb689df8f365bf6e0b9aca036501331c50cba) distinguish an ordered address from a scalar shell number; [the neutral wreath atlas](https://github.com/eliottcassidy2000/math/commit/375c0281f1afdf2521300f06c0559dc411a25a71) motivates preserving equal marginal reports while changing structure; [the pinned Moore Laplacian](https://github.com/eliottcassidy2000/math/commit/5f25eb5be8dea203a931ca2a86efe55937744de5) separates the inverse on a named port from global existence. The [earlier Selberg sieve square](https://github.com/eliottcassidy2000/abstract-structures/commit/1b7b6caa73a9ceb844a920d70c6562af44468f74) is a different mechanism and does not by itself supply these interpolating functions or a lower bound on actual prime patterns.
