# The exact quota correction to the marked transport height

**PROVED in the finite nonnegative matching/assignment model.** Extend the [Lean height crosswalk and ordinary determinant inequality](https://github.com/eliottcassidy2000/math/blob/d12730d2c9f627beb9ff2ddfd82c7762fa4da9c2/research/absolute-shtuka-source-height-transport-determinant-entropy.md). For a fixed nonnegative weight matrix A, prescribed feasible nonnegative rational column masses s, and row masses one, define
```
F(W)= Σ W_ij log(A_ij) − Σ W_ij log W_ij.
```
Use supported feasible transports, with 0 log 0 interpreted by continuity, and let W* be the unique maximizer. Replicate each row L times, imposing exact integer column occupancies Ls_j; take L through common denominator multiples. Let Z_L be the sum of products of A-entries over these distinguished row assignments. If X is the column occupancy vector from one block of independent W*-row draws and X_1,...,X_L are independent copies, then exactly
```
log Z_L = L F(W*) + log P(X₁+...+X_L=Ls).
```
This is an exact correction for the entropy optimum, separate from cancellation if assignments carry signs.

## Finite identity, including forced zeros

Discard any allowed entry which is zero in every feasible transport. Any quota assignment can use only surviving entries, because its rowwise empirical frequencies form a feasible transport. Conversely averaging witnesses gives a feasible W with every surviving entry positive. The entropy singularity at zero and a short displacement toward this witness force the maximizer to be positive on the surviving support. Strict concavity gives uniqueness. On the active support, stationarity in the kernel of the row and column constraints gives real row and column multipliers: W*_(ij)=A_ij r_i c_j with positive r_i,c_j. Redundant constraints do not change this conclusion, since the annihilator of the kernel is the row span of the constraints. At W*, F(W*)=−Σ log r_i−Σs_j log c_j. On an exact quota assignment the product of the correction factors is exp(−L F(W*)), independent of the assignment. Summing gives the identity.

For a full square matching at L=1, Z₁=per A and the probability is per W*. Thus the optimized transport slack is exactly −log per W*, not just the entropy subadditivity gap evaluated on the Gibbs matching marginals. Conditioning independent W* rows on meeting the complete column quota reproduces the original weighted assignment law. The signed determinant slack has the additional term log(per|B|/|det B|) for the same marked B.

## The sharp replicated penalty counts independent column quotas

Join two used columns if some active row can choose either. Let c be the number of connected components of this graph and d the number of used columns minus c. Remove one reference column from each component; its count is determined by the other counts in that component because each row's possible columns lie in a single component. Let Σ be the covariance of the remaining d occupancies from one block. For d>0,
```
log Z_L = L F(W*) − (d/2)log(2πL) − (1/2)log det Σ + o(1).
```
The d=0 case is deterministic with no penalty; empty covariance determinant is one.

For the lattice calculation, changing a single row choice among two allowed columns gives e_j−e_k, projected by deleting references. Every such switch has positive probability in both configurations. Their integer span is all Z^d: a spanning tree in each connected component supplies the differences e_j−e_ref. Consequently the reduced one-block law's characteristic function has modulus one only at 0 in the frequency torus; otherwise some two supported values have unequal phases. Its covariance is positive definite by the same spanning argument. At compatible L use Fourier inversion for the probability of the reduced target Ls: after centering, the one-block characteristic function is 1−θᵀΣθ/2+O(|θ|³) near zero. The compact complement of a small neighborhood contributes exponentially little. In the neighborhood substitute θ=z/√L, with Gaussian domination from positive covariance. The result is (2πL)^(-d/2)(det Σ)^(-1/2)(1+o(1)), with no hidden index since the integer lattice was saturated. This proof is for a fixed matrix and fixed prescribed masses; it does not assert errors uniform in a growing or nearly disconnected support.

For example, with two identical all-one rows and column masses (1/2,3/2), both row probabilities in column one are 1/4. For even L the probability is the mass of Bin(2L,1/4) at L/2. The reduced variance per block is 3/8, so the correction probability is asymptotically √(4/(3πL)). Adding a deterministic component adds no effective quota direction. No arithmetic height axiom, mixed-characteristic comparison, or absolute-shtuka construction follows.
