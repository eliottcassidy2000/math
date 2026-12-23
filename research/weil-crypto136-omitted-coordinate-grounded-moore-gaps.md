# Omitted-coordinate agreement and sharp grounded Moore gaps (directory 136)

[Source overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000136-nike-party-separation/README.md) introductory abstract omission pattern only. Here all objects are ordinary real square-integrable functions on independent coordinates. No key-exchange construction, analysis of security or protocol extension is involved.

Let X_1,...,X_N be independent variables, each with a nonzero centered L² function. For each i choose a real f_i that does not depend on X_i. For a connected unweighted graph G on the N indices let
   D_G=Σ_{ij∈E(G)} E(f_i−f_j)².
Write f_i=Σ_{S⊂[N]} f_{i,S} in the orthogonal ANOVA decomposition with all functions centered in every coordinate of S. In particular f_{i,S}=0 whenever i∈S.

**Theorem 1 (exact hierarchy).** For 1≤d<N put
   γ_d(G)=min_{|S|=d} λ_min(L_G[V\S,V\S]).
Then
   D_G ≥ Σ_{ij∈E(G)}(Ef_i−Ef_j)²
           + Σ_{S nonempty} γ_|S|(G) Σ_i ||f_{i,S}||²,
where the term for S=[N] is zero. Each positive-order constant is sharp independently, not merely a bound on total variance. In particular D_G=0 forces all f_i to equal the same constant.

Proof: for fixed S, the vector of ANOVA terms has a zero entry at each i∈S. Its Dirichlet energy uses the grounded principal Laplacian on the remaining entries. Orthogonality adds the energies exactly. Sharpness is obtained by taking f_{i,S}=u_i∏_{j∈S}h_j(X_j), where u is a minimizing grounded eigenvector padded by zeros and all h_j have mean zero and variance one. This is a valid omission family. The independence hypothesis matters; perfectly correlated coordinates can carry an agreed nonconstant function.

For K_N the grounded matrix is N I−J on N−d entries, hence γ_d=d. For C_N, the remaining runs give path matrices with diagonal 2 and off-diagonal −1. The longest run has at most N−d entries, achieved by contiguous omissions, so γ_d=2−2cos(π/(N−d+1)). Both are exact for every d. For K_{a,b}, grounding s left and t right leaves A=a−s, B=b−t; if both are positive the least eigenvalue is (a+b−sqrt((a−b)²+4AB))/2, by restricting to constant shores. If only one shore remains the grounded matrix is its degree times identity. Minimizing over s+t=d maximizes AB among the feasible splits when both remain.

## Moore graph: exact degree-one and degree-two interaction costs

Suppose a degree-k diameter-two Moore graph exists, k≥2. It has N=k²+1, adjacency A satisfying A²=(k−1)I−A+J (adjacent vertices have zero common neighbors, nonadjacent have exactly one), and Laplacian kI−A.

For one grounded vertex, the two remaining distance layers have adjacency quotient [[0,k−1],[1,k−1]]. The positive quotient eigenvector lifts to a positive eigenvector on the complement, so by Perron–Frobenius the top eigenvalue is the positive quadratic root. Therefore
        γ_1 = [k+1−sqrt((k+1)²−4)]/2.
In particular C5 gives (3−√5)/2, Petersen gives 2−√3, Hoffman–Singleton gives 4−√15. For hypothetical k=57 it would be 29−√840. This is conditional, not evidence of existence.

There is an exact *two-ground* distinction. For any removed pair S, put ε=1 if adjacent, 0 otherwise, and let t=ρ(A_{V\S}). Then
                 (k−t)(t+1+ε)=2.
Consequently the lower grounded eigenvalue for two omitted variables is achieved at adjacent omissions, and
             γ_2 = [k+2−sqrt((k+2)²−8)]/2.
The nonadjacent pair instead has (k+1−sqrt((k+1)²−8))/2.
Proof. The Moore identity implies
 (tI−A)^−1 = [(t+1)I+A+J/(t−k)]/(t²+t−k+1).
The top remaining t lies strictly below k by connectedness of the original graph. The average remaining degree is at least k−2k/(k²−1), which exceeds the positive nontrivial adjacency eigenvalue (−1+sqrt(4k−3))/2 (check k=2 directly; for k≥3 the average bound exceeds k−1). Hence t is not an eigenvalue of A, and t>0. Jacobi's complementary minor identity now says the restricted resolvent on S is singular. Its numerator is (t+1)I+A_S+J/(t−k); in the antisymmetric direction its eigenvalue t+1−ε>0, so the symmetric eigenvalue t+1+ε+2/(t−k) must vanish. The smaller root of λ(k+1+ε−λ)=2 is the grounded value λ=k−t; indeed t exceeds the nontrivial eigenvalue and λ≤2k/(k²−1), selecting the smaller root (k=2 also directly since λ≤4/3 and the larger root is ≥2). As ε increases, the smaller root decreases. QED.

For C5, the adjacent/nonadjacent two-omission costs are 2−√2 and 1. For Petersen they are (5−√17)/2 and 2−√2. In degree57 they would be (59−√3473)/2 and (58−√3356)/2, respectively. There is thus a named distinction even when pair order and deleted cardinality agree.

## Structural joins

- [Signed divisor grounded 3+1 determinant](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/05-knowledge/results/signed_divisor_frobenius_and_grounded_three_plus_one_20261209.md): grounding retains actual connectivity rather than just Euler counts; here grounding precisely the omitted variables retains the interaction dependence.
- [Tournament clock pins and visible poles](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/research/tournament-clock-pins-visible-poles-by-boundary-distance.md): the free path intervals govern spectral visibility. In the cycle omission case the longest such interval literally governs the sharp smallest eigenvalue, not only a lower bound.
- [Fermat-shift sieve conditional variance](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/05-knowledge/results/hardy_erdos1209_conditional_phase_tail_variance_20261212.md): single-prime centered projections are orthogonal in a Haar-random residue model. Our ANOVA expansion retains all multi-prime orders, if independent coordinates and omission functions are actually present; it does not turn integer prime shifts into independent samples.
- Peer [directed symmetric-group mixing via sorted energy](https://github.com/eliottcassidy2000/math/commit/80f55aca4377ae03c370a54c14e5b5120b7f75ba): the path energy supplies an order-N^−2 bound. Here an omitted-coordinate cycle has exact order-N^−2 grounded constant, while a complete graph has unit constant and a degree-k Moore graph ∼1/k. These are distinct Dirichlet problems sharing the graph-energy mechanism.

The result prices consensus among omitted-coordinate readouts, not the existence of a Moore graph or a proof about real prime gaps.
