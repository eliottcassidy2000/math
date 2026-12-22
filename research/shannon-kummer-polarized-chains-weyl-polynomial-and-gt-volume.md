# Polarized Kummer chains: an exact Weyl-polynomial dictionary and Gelfand–Tsetlin limit

2026-12-22. Extends [Hadamard's all-depth flag recursion](https://github.com/eliottcassidy2000/math/blob/d063837088bcff13438632253590a16d9693097d/research/hadamard-kummer-all-depth-marked-richelot-factorization-flag-recursion.md), [Gauss's multiplier-eight census](https://github.com/eliottcassidy2000/math/blob/b926d458fadc72edebd0f8bbcd0079edc87285c1/research/gauss-kummer-genus49-three-stage-polarized-factorization-count.md), and [Erdős's continuation weighting](https://github.com/eliottcassidy2000/math/blob/483f5590d874befc6a512400444d7e4745fd073f/research/erdos-simplex-kummer-polarized-three-four-stage-factorization-counts.md).

This counts complete marked geometric principally polarized chains, not Galois-rational or unmarked chains. All formulas apply to the abstract perfect alternating local module with residue field F_q (q prime power); actual character isogenies above use q=2.

**Theorem.** Fix residual multiplier q^s in the finite symplectic counting model (for a DVR use uniformizer exponent s). Pair exponents are (i,s-i) with multiplicities m_i, 0<=i<=d=floor(s/2). Write M_i=sum_{a>=i}m_a for 1<=i<=d, and omit the forced type 0. The marked complete-chain count F_s(q;M) is a polynomial with nonnegative integer coefficients. Its degree is
```
E_s(M)=sum_{i=1}^d binom(M_i+1,2).
```
Its q=1 specialization is the thin, independent-pair count prod_{i=1}^d binom(s,i)^(m_i). Its leading coefficient is the exact integer interlacing-pattern count W_s(M), with closed formulas:
```
s=2d:   x_i=M_i+d-i+1/2,
 W_s=prod_{i<j}(x_i²-x_j²) / prod_{j=1}^{d-1}(2j)!;
s=2d+1: x_i=M_i+d-i+1,
 W_s=prod_i x_i * prod_{i<j}(x_i²-x_j²) / prod_{j=1}^{d}(2j-1)!.
```
The odd formula is precisely the type-C_d Weyl dimension with highest weight M. The even formula is its half-row interlacing counterpart, not the D_d Weyl dimension. This is a literal dictionary between the all-depth finite polarized-chain polynomial and a classical representation-theoretic polytope at its two ends.

At fixed q>1,s and top sizes M_i=N lambda_i+O(1), lambda_1>...>lambda_d>0, the total is
```
F_s(q;M) = q^E G_q^D P_q^d [ V_s(M) + O_{q,s,lambda}(N^(D-1)) ],
D=floor((s-1)^2/4),
G_q=prod_{i>=1}(1-q^-i)^-1, P_q=prod_{i>=1}(1+q^-i),
V_(2d)=prod_{i<j}(M_i²-M_j²)/prod_{j=1}^{d-1}(2j)!,
V_(2d+1)=prod_i M_i * prod_{i<j}(M_i²-M_j²)/prod_{j=1}^{d}(2j-1)!.
```
After dividing the flag sizes by N, a uniformly sampled complete marked chain converges to uniform Lebesgue measure on that interlacing polytope. In fact its discrete profile law differs in total variation from the uniform law on allowed integer interlacing arrays by O(1/N). This is not the law of a uniformly chosen first intermediate. The estimates here are for fixed s, not uniform as simplex rank grows.

## Exact Gelfand–Tsetlin transition from the flag recursion

After taking the forced radical of type 0, put W the long-axis isotropic span of all unbalanced pairs. Its nested subspaces W_i are the flags of increasing type i. Let j_i be the incremental dimension of the intersection with the i-th grade of W. These range independently over 0<=j_i<=m_i, i<=b=floor((s-1)/2). A balanced block of dimension 2l exists only when s is even, l=m_d (else l=0). First-stage choices have multiplicity
```
N(j)= prod_i [m_i j_i]_q
       * q^(sum_{i<j}(m_i-j_i)j_j)
       * q^((R(R+1))/2 + l R) * Lag_q(l),
R=sum_i(m_i-j_i), Lag_q(l)=prod_{i=1}^l(q^i+1).
```
Indeed choose the intersection U in W by its flag dimensions: Gaussian choices in each grade, with maps from a later chosen subspace to the earlier unused coordinates. In the quotient by U, choose the remaining Lagrangian disjoint from W/U. First choose a Lagrangian in the balanced symplectic quotient, lift it by maps to W/U (q^(lR)), then choose a complementary Lagrangian in the residual 2R-space transverse to W/U (q^(R(R+1)/2)). This proves the factor formula by actual flags.

Hadamard's socle-dual law identifies the new kernel type. In paired coordinates the j_i long selections of type (i,s-i) become (i,s-i-1), the other m_i-j_i short selections become (i-1,s-i), and balanced pairs become (d-1,d). Type zero remains forced. Hence in cumulative tail coordinates the next row is precisely
```
M_{i+1} <= M'_i = M_{i+1}+j_i <= M_i, 1<=i<=b,
M_{d+1}=0.
```
For s odd this repeats the row length; for s even it shortens it by one. Iterating gives the symplectic Gelfand–Tsetlin array for odd s, and the corresponding one-half-step pattern for even s. See [the classical symplectic Gelfand–Zetlin polytope definition](https://armj.math.stonybrook.edu/pdf-Springer-final/019-0125.pdf#page=8) for the established representation-theoretic object. The identification and counting below follow from the displayed recurrence alone.

## Why every continuation profile has the same leading q-degree

Each normalized Gaussian binomial is monic, degree j_i(m_i-j_i), and each Lagrangian polynomial monic degree l(l+1)/2. Set r_i=m_i-j_i. Adding the lift exponent and transverse exponent to these degrees gives
```
deg N(j)
 = sum_i [binom(m_i+1,2)-binom(j_i+1,2)+r_i M_{i+1}]
   + (even s ? binom(l+1,2) : 0)
 = E_s(M)-E_(s-1)(M').
```
The cancellation uses the actual M' row, not an average branch multiplicity. Along EVERY full chain these exponents telescope to E_s, with leading coefficient one for each profile product. Therefore F_s is positive polynomial, degree exactly E_s, and its leading coefficient counts precisely all integer interlacing arrays. At q=1 the same recurrence reduces to ordinary binomial choices, no graph-lift factors, and 2 choices at each currently balanced coordinate pair. Equivalently each initially named pair schedules i short-axis removals among s total steps; its binomial(s,i) sequence count is independent of the others. This proves the q=1 product (including forced type zero with binomial(s,0)=1).

## Closed leading coefficient: finite-difference determinant, not empirical fitting

Let W_s be the array count, W_2=1. It is the iterated inclusive sum over M'_i in [M_{i+1},M_i]. The two displayed formulas follow by alternating discrete integration of determinants. For the even step s=2d, assume the previous odd determinant has columns z^{2j-1}, 1<=j<=d-1, with z_i=M'_i+d-i. The inclusive range for z_i is from x_{i+1}+1/2 to x_i-1/2, where x_i=M_i+d-i+1/2. For each j there is an even polynomial S_j of degree 2j, leading coefficient 1/(2j), satisfying S_j(z+1/2)-S_j(z-1/2)=z^{2j-1}; find it by triangular degree elimination. Thus summing each row gives differences S_j(x_i)-S_j(x_{i+1}). Augment with a constant column and telescope rows, obtaining the Vandermonde in x_i² times the leading coefficients. Starting from the odd denominator prod_{j<d}(2j-1)!, the new factors 2j produce exactly prod_{j<d}(2j)!.

For the odd step s=2d+1, use the even determinant with columns z^{2j}, 0<=j<=d-1. Now the same inclusive summation has boundary x_i=M_i+d-i+1, x_{d+1}=0, and odd antiderivative polynomials of degree 2j+1 with leading coefficient 1/(2j+1) and value zero at zero. Telescope differences to determinant at x_i; its odd powers give prod x_i times Vandermonde in squares. Multiply prior factorials by the odd factors. This proves both formulas all ranks including zero or equal multiplicities. No external Weyl formula is needed.

## Fixed-q large-size law and complete-chain bias

Normalize each term of the recurrence by its leading q-power. A Gaussian coefficient [m j]_q divided by q^{j(m-j)} converges to G_q when j,m-j both grow, with uniform error O_q(q^-j+q^-(m-j)); it stays bounded for all dimensions. Likewise Lag_q(l) / q^{l(l+1)/2} converges to P_q with error O_q(q^-l). A full interior profile has D=sum_{u=2}^s floor((u-1)/2) Gaussian factors and d balanced-step Lagrangian factors. Since s is fixed, its normalized weight tends to G_q^D P_q^d, independently of the particular interior profile.

The boundary slacks j,m-j,l are nonnegative linear functions of the interlacing coordinates. With top row scaling strictly inside its chamber, the number of lattice profiles at any fixed small slack is O(N^(D-1)). The geometric error factors q^-slack sum to O(N^(D-1)) over the entire polytope. Thus the normalized weights differ in total absolute mass from the constant weight by O(N^(D-1)). The lattice count is V_s(M)+O(N^(D-1)), by the leading coefficient's exact polynomial formula above; equivalently ordinary unit-box Riemann sums on the bounded polytope. This proves the asymptotic and the total variation comparison. V_s is exactly the leading homogeneous part of W_s. It can also be obtained by integrating ordinary monomials in the same row-difference determinant.

Example s=4 types (1,3)^m,(2,2)^l (forced type zero omitted). Here E=binom(m+l+1,2)+binom(l+1,2), V=ml+m²/2. With l/m→lambda>0, normalized successive intersection dimensions are jointly uniform on the trapezoid 0<=u<=1,0<=v<=u+lambda. The first dimension alone has density (u+lambda)/(lambda+1/2), not a uniform law unless the balanced block dominates. For q=2, G_q P_q≈8.2559879358. Direct sums at m=l=20,50,80 give ratios actual/[2^E (G_q P_q)^2 V] of .80105,.91778,.94820, approaching 1. At m=64,l=45 the exact count has 2122 digits, beginning 542829501771050659896079713941, independently recovering Hadamard.

## Replay and archive synthesis

Exhaustive recursive profile counts for 658 weakly decreasing integer top rows M_i<=6, 2<=s<=9, exactly match the determinant formulas by integer arithmetic. For s=5,M=(3,2), W=40; for s=6,M=(3,2,1), W=105. These are profile counts, not counts of all geometric chain lifts.

Three archive mechanisms:
- [October S96 symplectic F1 skeleton and glue](https://github.com/eliottcassidy2000/math/blob/f12f2d539bbec3e0331b5feeb27d94f71bdd02a1/05-knowledge/results/session96_sha_pairing_growth_20261029/f1/SYMPLECTIC_SKELETON_AND_GLUE.md) gives actual q=1 signed-coordinate Lagrangian counts. Here the entire chain polynomial specializes to the independent-pair schedule, while its leading coefficient is the Weyl-dimensional flag-profile space.
- [Harmonic capped arity interlacing and signed minors](https://github.com/eliottcassidy2000/math/blob/f12f2d539bbec3e0331b5feeb27d94f71bdd02a1/05-knowledge/results/harmonic_capped_arity_exact_rank_and_signed_modes_20261210.md) uses integration over interlacing supports with actual determinant signs. The alternating finite-difference determinant here reads the same kind of structure exactly, in a separate setting.
- [November Chan–Pak SCC metagraph fiber grammar](https://github.com/eliottcassidy2000/math/blob/f12f2d539bbec3e0331b5feeb27d94f71bdd02a1/05-knowledge/results/chanpak_core_offsets_and_fiber_grammar_20261114/METAGRAPH.md) insists on weights from actual pointed extension fibers rather than only class paths. Our complete-chain profile law differs from a first-stage fiber projection for that precise reason.

No arithmetic descent, integral character splitting, or finiteness result for Sha is deduced.
