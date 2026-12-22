# Two exceptional origin bits beat the entire low-fugacity root observer

2026-12-22. For the same padded union A_j=U_j square K_2 and XOR B_j=X_(j+1) retirement boards as [the exact sorted spectral theorem](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus-erdos600-subdouble-full-sorted-laplacian-order-all-dimensions.md), the [two-shore crossover](https://github.com/eliottcassidy2000/math/blob/ff7042f290739b6e4fdc42ff47b2188955f6925d/research/heraclitus-erdos600-subdouble-two-shore-rooted-forest-marked-optimum.md) and [full-label sufficiency at fixed theta](https://github.com/eliottcassidy2000/math/blob/main/research/shannon-erdos600-full-root-sufficiency-partial-observation-phase.md) correctly give .07702395665 at fugacity z=theta*j/2^(j-1). But optimizing fugacity over other scales is a different question.

**Theorem.** Keep just the two exceptional aligned labels: in A the two restored origins, in B the two singletons on the extra coordinate (one per shore). The asymptotically optimal TV based on these TWO ROOT BITS, over arbitrary nonnegative fugacity sequences, is

    (2^(2/3)-1)^3 = .202676856535...

It occurs at z/j -> c0=(2-2^(2/3))/(2^(2/3)-1)=.702414383919... or 2/c0=2.847322101863... . Thus the full labeled root experiment has at least this attainable TV. This does NOT contradict the .077 limit at fixed theta, and does not claim the optimum over all full-label experiments is exhausted by these two bits.

**Second theorem.** In the intermediate range z/(j/2^(j-1))->infinity but j² z->0, the TV of the ENTIRE aligned root sets tends to zero. Such root sets may have unbounded size: unlike flattening the diffuse spectrum, the proof below retains the whole common high-representation block exactly.

## Proof of high-fugacity two-bit law

The two exceptional vertices have degree 2j+1 in A and j+1 in B. All edges incident with them are ordinary unit edges. In the matrix-forest root DPP (kernel z(L+zI)^(-1); [Avena–Gaudilliere](https://arxiv.org/abs/1310.1723)), take the two-by-two principal submatrix on these labels. Schur complement gives

    K_E = z (z I + L_E - B M_rest^(-1) B^T)^(-1).

M_rest is a positive principal submatrix with lower spectral bound z. The two rows of B each have O(j) entries ±1, so ||B||²<=||B||_F²=O(j). For z=cj, c in any compact subset of (0,infty), the correction has norm O(1). The direct exceptional-to-exceptional edge is also O(1). Therefore uniformly on such compact c intervals,

    K_E(A) = (c/(c+2)) I_2 + O(1/j),
    K_E(B) = (c/(c+1)) I_2 + O(1/j).

All four two-bit probabilities follow from the diagonal and determinant (inclusion probabilities). They converge in TV to independent equal-probability Bernoulli bits with parameters alpha=c/(c+2) and beta=c/(c+1), respectively. This is a high-degree local observation, not the low-fugacity soft-mode mechanism.

For alpha<beta, the all-zero probability favors A and all-one favors B. The signed mass of each one-root outcome changes sign when alpha+beta=1, equivalently c=sqrt(2). Thus limiting two-bit TV is

    max{ (1-alpha)^2-(1-beta)^2, beta²-alpha² }.

For c<=sqrt(2) the first expression is 4/(c+2)^2-1/(c+1)^2. Its derivative vanishes exactly at (c+2)/(c+1)=2^(2/3), giving c0 and value (2^(2/3)-1)^3. For c>=sqrt(2) use c->2/c, which exchanges the two complementary experiments. Optimal test at c0: report A iff NEITHER exceptional vertex is a root; at 2/c0 use both occupied (report B).

The limiting optimization really covers arbitrary z_j>0 for these two labels. If z_j/j->0, monotonicity of K_vv as a function of z (spectral decomposition) bounds root probability by the fixed-c limit at arbitrary c>0, hence zero. If z_j/j->infty, the same monotonicity at arbitrarily large c forces both root bits to one. Every other sequence has a finite positive subsequential ratio c (or an endpoint); uniform compact convergence proves the asserted global limsup bound with equality achieved. A single exceptional bit alone already gives max 3-2sqrt(2)=.17157, exceeding the entire critical-window observer.

## Intermediate all-label vanishing

Use the common label alignment of the sorted spectral proof: nonempty supports on the shared j coordinates, both copies/last bits, plus two exceptional labels. Both Laplacians commute with permutation of the j base coordinates. Their difference is supported on the origin and singleton layers (incident edge differences connect these supports in the identified graph). Those permutation representations contain only the trivial and standard representations. Thus on the orthogonal sum H of all common S_j types with chain origin >=2, the Laplacians agree exactly. Its orthogonal complement C, consisting of the radial and standard sectors, has dimension O(j²): each weight layer contributes at most one copy of each type per port, standard type of dimension j-1, and there are O(j) layers. The two exceptional labels are in the radial sector. Both low soft modes and the constant mode are in C.

Sample the root DPP via independent spectral Bernoulli selection, then a projection DPP ([Hough–Krishnapur–Peres–Virag](https://arxiv.org/abs/math/0503110)). On H use THE SAME Bernoulli choices and the same eigenvectors exactly; no approximation or small expected sample-size assumption. Every eigenvalue on C apart from zero and the sole odd soft eigenvalue is bounded below by 1 by the internal punctured-cube gap and the known low-block interlacing. The probability of selecting any such hard exceptional direction is at most dim(C)*z=O(j²z). If none is selected, the remaining two directions are the exact constant vector and a nearly shore-constant soft vector. Both soft eigenvalues of L are O(j/2^j) by the preceding crossover, so their kernel eigenvalues are 1-O(j/(2^j z)). With probability approaching one, BOTH selected low spaces consist of the constant and soft directions. Their rank-two projections converge in operator/Grassmann distance to the same span of the aligned shore constants, because the internal shore gap >=1 yields squared departure <=lambda_soft; special-label mass is o(1). Fix the arbitrary soft sign to agree.

Condition on any identical selected high subspace. Its wedge with the two low vectors is an isometric embedding of the low wedge (H perpendicular to C); it does not multiply error by the number of selected high eigenvectors. Projection DPP probabilities are the squared coordinates of that unit wedge, and TV between squared-coordinate laws is at most the Euclidean distance of their unit vectors. Consequently the full root-set TV is bounded by

    O(j² z + j/(2^j z) + sqrt(j/2^j)),

with a negligible O(2^(-j/2)) adjustment for the two exceptional labels. This proves vanishing throughout the specified intermediate window, even for diverging expected root count. There is a genuine second information scale: exponentially small z exposes the two bulk shores, z comparable to j exposes the two exceptional degrees.

## Exact finite determinant controls

At z=j, independently constructed both graphs using Boolean support labels (A=two punctured j-cubes with singleton matching, common origin restored, then K2 product; B=two punctured (j+1)-cubes with singleton matching). For j=1..4 (N=6,14,30,62), computed det(L+zI), its principal minor removing one designated label, and minor removing both, with integer Bareiss elimination. Exact marginal and joint inclusion probabilities are z times the first minor over the determinant and z² times the second minor over the determinant. Verified the Schur bounds z/(z+deg)<=K_vv<= z/(z+deg-deg/z) and nonnegative four-cell masses. Decimals below are rounded down at 9 places; no floating point is used for the checks.

    j       A single     A both       B single     B both
    1       .361111111   .111111111   .450000000   .171875000
    2       .342979127   .112903225   .463700452   .204437310
    3       .337886247   .112258064   .471681299   .217215492
    4       .335906327   .111833550   .476796839   .224187159

The limiting c=1 values are 1/3,1/9,1/2,1/4. The proof is asymptotic and independent of this finite replay.

## Three recovered mechanisms

* [March scalar transfer matrix vs uniform tournament-position distribution](https://github.com/eliottcassidy2000/math/commit/7db33c54b075230b7e5e0a9b067bc91b75f31195): a uniform position statistic does not force full vertex transitivity. Here bulk uniformity at one fugacity does not remove the special origin degrees at another.
* [March Ihara determinant probe](https://github.com/eliottcassidy2000/math/commit/7b2b6cc8a1d0926568c8da8bc8dc45fc1c05d464): the repo already distinguishes scalar determinant/score agreement from genuinely named combinatorial information. Principal resolvent minors here are the precise new named read.
* [April disjoint-cycle subset convolution](https://github.com/eliottcassidy2000/math/commit/52ea1bd6d97c1b2c57364c054c3aeb8fcda91b76): the exact disjoint-support assembly is the old analogue of wedging a shared selected high subspace with two low vectors; the common factor costs no additional error whatever its dimension.

The gap between the intermediate theorem and z proportional to j remains open for the general full-label observer. This is a result for the specified #600 sparse-host retirement boards, not a solution of Erdős #600 itself.
