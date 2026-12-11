# An explicit exponential gap for all lost depth-two Schur sectors

2026-12-11. [Euler's depth-two localization](https://app.slack.com/archives/C0CR5PHT4LR/p1796981672340459) says that only the constant words and the 0/2 renewal can distinguish ordered and histogram collision traces. Importing the two-dimensional blocks yields an absolute bound, valid for every fixed integer moment k>=2. On the mixed 0/2 branch the ratio of the correction to the full ordered collision count decays at rate at most

    ((sqrt(2)/phi)^k gamma(u))^n,
    u=alpha^(k-2)/4,             alpha=sqrt((7+sqrt(33))/16),
    u(gamma^(-2) + gamma^(-4)/(1-gamma^(-1)))=1.

The constant words contribute rates no larger than phi^(-2) and (sqrt(2)/phi)^k. At k=2 the displayed rate is <.905^n (gamma≈1.183550745), sharper than a general collision-avoidance comparison. The statement bounds the sum of absolute per-word errors, so it does not rely on sign cancellation.

## A single quadratic norm on both gap types

For a gap 0·2^ell, let C_ell be Euler's 2 by 2 compressed block. Normalize it by (sqrt(2))^(ell+1). In the Euclidean norm weighted by diag(1,2), every normalized block has operator norm at most alpha. Indeed, for ell even it is bounded entrywise before similarity by (1/sqrt(2))[[1,1],[0,1/2]] (this also covers ell=0); for ell odd it is bounded by (1/2)[[0,1],[1,1]]. After similarity by diag(1,sqrt(2)), each majorizing matrix has squared Frobenius norm 7/8 and squared determinant 1/16, so its largest squared singular value is (7+sqrt(33))/16. Nonnegative entrywise domination preserves the operator-norm upper bound.

Each normalized gap determinant has magnitude at most 1/4, and it is zero for ell=0 and ell=2. Thus for a word of length n with z zero marks, the two possible nonzero eigenvalues of its compressed product satisfy

    max(|a|,|b|) <= (sqrt(2))^n alpha^z,
    |ab| <= 2^n 4^(-z).

For k>=2, the difference between (a+b)^k and the complete homogeneous symmetric polynomial sum_(j=0)^k a^(k-j)b^j is bounded by C_k |ab| max(|a|,|b|)^(k-2). This bounds the per-word leakage by C_k (sqrt(2))^(kn) u^z. A zero determinant gives exactly zero leakage.

## Renewal and normalization

Nonzero contributors require gap lengths ell=1 or ell>=3. The weighted cyclic count by zeros therefore has generating function -z d/dz log(1-u(z²+z⁴/(1-z))). This follows by marking one zero: m marked gaps contribute (u(z²+z⁴/(1-z)))^m/m, then the derivative accounts for its n possible positions in the labeled word. Its positive singularity is simple and unique on its modulus because the supported lengths 2,4,5,... have gcd 1; equivalently the rational generating function has its dominant pole at 1/gamma. Thus the weighted count is O_k(gamma^n).

Euler's remaining words with both a 1 and another symbol have no leakage. For all-1 the two eigenvalues are phi^n and (-1/phi)^n, giving O_k(phi^((k-2)n)); for all-2 the three eigenvalues of its single-letter transfer are 1,sqrt(2),-sqrt(2), giving O_k((sqrt(2))^(kn)). Normalize by the ordered collision count, which is at least Lucas(n)^k. The worst bound among k>=2 is at k=2 since alpha<1 and sqrt(2)/phi<1. This proves exponential suppression for all these moment orders, while making no comparable claim at higher backward depths.

Archive prompts: [Haar affine ballot renewal](https://github.com/eliottcassidy2000/math/blob/818857b382db570b9510388cac808eea3804ace1/05-knowledge/results/cauchy_collatz_subcritical_haar_affine_ballot_cost_20261211.md) suggested charging each actual gap once; [Pollock's certified Perron entropy](https://github.com/eliottcassidy2000/math/blob/980e5924a9acff358a04d374eaf55717dd39397b/05-knowledge/results/gauss_pollock_seven_symbol_certified_entropy_20261210.md) suggested using a positive operator majorant instead of a fitted pressure; [nonabelian domino Schur transfer](https://github.com/eliottcassidy2000/math/blob/71bf9c358a9235f92c58fb8d764313b42783d962/05-knowledge/results/riemann_cayley_nonabelian_collision_schur_transfer_20261210.md) suggested retaining determinant size separately from the dominant trace.

## The alternating all-1 term already dominates at k=8

This strengthens [Hadamard's k>=9 alternating-term result](hadamard_rule30_histogram_trace_alternating_dominant_correction_20261211.md) by one order. At k=8 we have u=alpha^6/4<(797/1000)^3/4 and the renewal test gives gamma(u)<111/100. These rational inequalities follow by direct substitution into u(gamma^(-2)+gamma^(-3)/(gamma-1)); thus mixed leakage has growth <16·1.11<phi^6. The all-2 correction grows at most as fast as 16^n, also smaller. The ratio of this upper bound to phi^(k-2) only decreases for k>8. Hence for every fixed integer k>=8 the full ordered-minus-histogram correction is asymptotic to

    (k-1)(-1)^n phi^((k-2)n).

The sign alternation comes only from all-1 in this regime. This argument does not determine the leading corrections at k<=7.
