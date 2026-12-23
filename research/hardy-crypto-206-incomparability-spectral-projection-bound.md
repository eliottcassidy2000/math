# Incomparability graph controls projection cancellation

Cyclic session 18/223, 000206, pinned [near-orthogonal components proof](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000206-real-ldc-superpolynomial-length/tex/components.tex). Read intro, geometric idea, walk, shrinking and components. This is a standalone refinement of the projection inequality using actual pair-compatibility graph. No revised asymptotic code theorem is claimed.

Let V_i be real or complex subspaces, P_i their orthogonal projections, Q the projection onto their sum. Form symmetric nonnegative C with zero diagonal and C_ij=||P_iP_j|| in operator norm (or any upper bounds). If ρ(C)<1,
Q ≼ (1−ρ(C))^(−1) Σ_i P_i.
Proof: on the external direct sum of the V_i, the operator X adds the components. For any tuple x, the cross terms of ||Xx||²−Σ||x_i||² have absolute value at most v^TCv (v_i=||x_i||), hence the Gram operator differs from identity in norm by at most ρ(C). All its eigenvalues are ≥1−ρ(C). The nonzero spectrum of XX* agrees, giving the inequality. This is sharp given only the pairwise upper bounds: when ρ(C)<1 the real matrix I−C is positive definite, hence the Gram matrix of unit vectors w_i. Lines spanned by these attain every prescribed overlap magnitude and have least frame eigenvalue exactly 1−ρ(C). The sharpness class is arbitrary subspaces, not necessarily the source's specific dilation.

The source constructs V_I for nonempty subsets of [q], with comparable subsets giving P_IP_J=0. Its compression computes ||P_IP_J||_F² as tr(Y_I T_(I∪J) Y_J T_(I∪J)) for incomparable pairs. Thus our bound applies to those projections with C_ij given by the square root of this trace, and can replace the source's global Frobenius test wherever its spectral radius is sufficiently small. In particular ρ(C)≤1/2 suffices for precisely the source's factor 2.

## Exact Boolean graph
The full set is isolated; on nonempty proper subsets let A_q be the incomparability graph. A uniform pairwise upper bound β gives C≤β A_q. Its Perron eigenvalue is the largest eigenvalue of the (q−1)-square equitable quotient
Q_kl=binom(q,l)−[binom(q−k,l−k) if l>k; binom(k,l) if l<k; 1 if l=k].
Indeed the subtracted term counts exactly the comparable l-subsets. Averaging a nonnegative Perron vector under coordinate permutations gives a nonzero vector constant on each level. At q=3 the graph is the triangular prism: triangles on the two levels and the three opposite matching edges. Its complement is C6. Thus ρ=3, and β≤1/6 guarantees factor 2; the source's Frobenius criterion requires β≤1/sqrt(72). The general threshold for invertibility in the abstract subspace model is β<1/ρ(A_q), sharp by I−βA_q.

## Asymptotic clock
As q→∞, ρ(A_q)=2^q−2(3/2)^q+O((5/4)^q).
To see this, put N=2^q−2 and write A_q=J−D, where D includes the diagonal/comparable pairs. At an index of size k the row sum of D is d_k=2^k+2^(q−k)−3. Its average is dbar=(2·3^q−5·2^q+4)/N. Its average square is O((5/2)^q), by binomial expansion and (a+b)^2≤2(a²+b²). Also ||D||≤||D||_F=O(3^(q/2))=o(N). In the decomposition into the constant unit vector and its orthogonal complement, A_q has first diagonal entry N−dbar, off-diagonal norm ≤sqrt(E d_k²), and complementary block norm ≤||D||. Rayleigh gives ρ≥N−dbar. The Schur complement gives ρ≤N−dbar+O(E d_k²/N) for sufficiently large q. Substitution proves the claimed expansion.

Verification: 16,298 exact vertex-level degree checks q=2..10. Perron values through q=10 via Collatz–Wielandt bounds (numerical): 1,3,8,19.4582364,44.5772389,98.1532852,210.3680281,442.4764799,918.3381055. All-order statements have the above analytic proof; no Lean build.

## Three archival transfer roots
- [Harborth's Petersen deletion prism](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/research/harborth-petersen-exact-deletion-prism-integral-drawings.md): same six-node graph appears literally at the q=3 compatibility seam, not merely the number six. Its complement is degree two, while the prism is degree three.
- [Gold four-collar chain cover](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/05-knowledge/results/gold_four_collar_20261019.md): incomparable components are the actual source of interaction; comparable parts are orthogonal.
- [Hadamard Moore depth-six spectral redundant pins](https://github.com/eliottcassidy2000/math/blob/345ed48dff4bb19af7fbb283ad417c75bc896694/research/hadamard-moore-depth-six-spectral-redundant-pins-1805.md): a spectral certificate can remove redundant absolute checks.
This is complementary to Euclid's noncommuting convex-geodesic approach: the final cancellation step no longer needs to charge every pair equally. The sharpness of this bound within the more constrained source dilation remains open.