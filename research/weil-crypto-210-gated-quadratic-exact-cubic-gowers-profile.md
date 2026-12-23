# A common-gate cubic has an exact U3 rank profile and sharp quadratic correlation

**PROVED, odd-field finite polynomial family.** Read [crypto-notes 210, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000210-gowers-u4-polynomial-inverse/README.md), especially the derivative matrix dependence. We calculate a complete contraction-rank law for a gated quadratic regarded as a cubic. This is not an inverse-theorem proof.

Let p be odd, Q(y)=1/2 y^T B y with symmetric m×m invertible B over F_p (radical coordinates can simply be dropped). Put F(x,y)=e_p(x Q(y)), x∈F_p. Let z=Pr_y[Q(y)=0].

For derivative direction a=(s,u), the third additive derivative of xQ is the constant symmetric trilinear form whose contraction at a has matrix

    M(a) = [[0, (Bu)^T], [Bu, sB]].

The exact rank is:
* s=0,u=0: rank 0;
* s=0,u≠0: rank 2;
* s≠0,Q(u)=0: rank m;
* s≠0,Q(u)≠0: rank m+1.

For s=0 the two off-diagonal blocks have independent image directions if Bu≠0. For s≠0, Schur complement of sB is −s^−1 u^T B u (2 is a unit). This proves the full table, including degenerate isotropic u.

Therefore the exact norm is

    ||F||_(U3)^8 =
      (1/p)[p^(−m)+(1−p^(−m))p^(−2)]
      +(1−1/p)[z p^(−m)+(1−z)p^(−m−1)].

Indeed the third additive derivative is constant in the base point; averaging its phase over the third shift kills all but the kernel of M(a) on the second shift, giving E_a p^(−rank M(a)). For odd m the nondegenerate quadratic zero probability is z=1/p; for even m it is 1/p ±(1−1/p)p^(−m/2), with plus sign for split type. This follows by diagonalizing Q and summing its quadratic Gauss sums over all nonzero scalar multiples (odd rank cancels by quadratic character; even rank keeps the discriminant sign). The rank table distinguishes split and nonsplit even quadratics of identical polar rank.

At fixed p and increasing m, U3^8→p^(−3), even as the typical nonzero-s gate contraction has rank m or m+1. A sparse fixed gate can therefore retain a nonvanishing Gowers contribution from its exceptional direction geometry; replacing its contraction by a typical rank loses this contribution.

## Exact optimal quadratic correlation for split even m≥4

Let P(x,y) be any degree≤2 polynomial. Its quadratic y-matrix C does not depend on x. For each x the phase xQ(y)−P(x,y) has quadratic matrix xB−C; its mean magnitude is at most p^(−r_x/2), where r_x=rank(xB−C) (the usual translation-square Gauss identity, with mean possibly zero if a linear term survives on the radical).

For x≠x', rank subadditivity applied to their invertible difference (x−x')B gives r_x+r_x'≥m. If every rank is ≥m/2, mean correlation≤p^(−m/4). Otherwise with smallest rank s<m/2, every other rank≥m−s and the triangle inequality gives
    p^−1[p^(−s/2)+(p−1)p^(−(m−s)/2)].
The bracket is convex on 0≤s≤m/2, so its maximum occurs at an endpoint. Hence over all quadratic P,

    |E F e_p(−P)| ≤ max{1/p+(1−1/p)p^(−m/2), p^(−m/4)}.

For m≥4 the first term is greater or equal because writing v=p^(−m/4) gives (1−v)(1−(p−1)v)≥0. If m is even and Q split, P=0 attains exactly that term: averaging over x gives indicator Q(y)=0, whose mean is z. Thus the optimal quadratic correlation is exactly the zero probability in that class. Even for nonsplit type or odd m the optimum tends to 1/p as m grows (the same lower example has mean z). No claim that the finite nonsplit optimizer is constant.

Exact direct modular elimination of contraction matrices checked 47,720 directions at p=3,5,7, m=1..4 and both diagonal last coefficients 1 and −1; all rank predictions and numerical norm formula controls agree. The optimization proof is analytic.

## Archive and peer

* [Transitive-subset parity forest pin theorem](hadamard-transitive-parity-sharp-forest-pin-budget.md): exceptional pinned directions can change the highest surviving derivative; our gate gives an explicit low-rank exceptional family across odd fields.
* [Polarized Frobenius real-quadratic comparison](../05-knowledge/results/gauss_quadratic_frobenius_polarized_trace_rank_20261212.md): quadratic rank alone misses a discriminant sign. Here that sign enters the contraction-rank probabilities, not just a formal local label.
* [Arbitrary quadratic-slice multiplexer](weil-crypto-208-quadratic-slice-multiplexer-sharp-noise.md): common control can yield sharp global norm information from exact slice laws; this is the complementary odd-characteristic Gowers/statistical example.
* Peer [ternary Pollock elliptic factor decomposition](https://github.com/eliottcassidy2000/math/commit/e79585855755c18aacda3c16d5dd924f8ca66429) splits trace behavior by a common quadratic character; our even-rank split sign likewise changes actual arithmetic counts despite identical m.

No general U4 inverse bound, universal polynomial-rank theorem, global Pollock or absolute shtuka result.