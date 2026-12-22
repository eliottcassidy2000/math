# Every marked polarized chain has the same leading power: a telescoping Smith potential

This extends [the self-dual flag factorization recursion](https://github.com/eliottcassidy2000/math/blob/d063837088bcff13438632253590a16d9693097d/research/hadamard-kummer-all-depth-marked-richelot-factorization-flag-recursion.md) and Weil's full-chain genus17 count. The geometric continuation multiplicities can differ substantially, but a complete *Smith-type path* has an invariant leading power of 2. The result is not a rational-point or Galois-descent claim.

Let K be the kernel of a multiplier-2^N isogeny of principally polarized g-dimensional abelian varieties. Retain the dimensions f_j of F_j=K[2]∩2^(j-1)K, j=1,...,N. The kernel pairs complementary exponents summing to N, so f_j+f_(N+1-j)=2g. Define

    P_N(f)=sum_{j=1}^{floor(N/2)} binom(f_j-g+1,2).

**Theorem.** For every legal marked Lagrangian quotient leading to residual Smith state f', the transition's multiplicity (for that flag profile) is between 2^p and a fixed-constant factor to the Nth power times 2^p, where

    p=P_N(f)-P_(N-1)(f').

Consequently on every complete chain of flag profiles the leading exponent telescopes to P_N(f). The entire geometric marked chain count satisfies

    P_N(f) <= log₂ Total <= P_N(f)+O(N² log(g+2)).

The theorem holds for arbitrary maximal isotropic finite subgroups of the stated type. The constants are absolute at prime 2.

## Proof of the cancellation

Let ell_j=dim(L∩F_j) for the first quotient L, set u_j=ell_j-ell_(j+1), b_j=f_j-f_(j+1), x_j=f_j-g, and s=floor(N/2). The flags from the preceding theorem imply
    f'_j=f_j-u_j,
    u_j+u_(N-j)=b_j,
    if N even then u_s=x_s (since b_s=2x_s).
For this last case x'_s=0, so the central term vanishes when passing to the new odd multiplier. Put D_k=sum_{i<=k}u_i, D=D_s.

The leading power from a selected high-flag transition j>s, j<N is
    u_j(b_j-u_j)+u_j[(f_(j+1)-r)-(ell_(j+1)-r)]
      = u_j(f_j-ell_j).
This is the ordinary leading Gaussian binomial exponent multiplied by the number of lifts through the previous flag. The remaining Lagrangian-disjointness count has leading exponent binom(D+1,2): if the remaining symplectic rank is d'=g-ell_(s+1)=D and the isotropic subspace to avoid has dimension h', the exponent
    h'(2d'-h'+1)/2 + (d'-h')(d'-h'+1)/2
is exactly d'(d'+1)/2.

Now write k=N-j. For each high j, duality gives f_j-ell_j=g-ell_(k+1)=D_k, and u_j=b_k-u_k. Therefore total leading exponent is

    binom(D+1,2) + sum_{k=1}^{s'} (b_k-u_k)D_k,

where s'=s for odd N and s'=s-1 for even N. In the odd case expand the sum over all k<=s. The identity
    binom(D+1,2) - sum u_k D_k = -sum u_k(u_k-1)/2
leaves sum b_k D_k = sum u_j (f_j-f_(s+1)) = sum u_j x_j. In the even case the omitted central summand is (b_s-u_s)D=x_s D; this cancels exactly the extra x_s D from f_(s+1)=g-x_s in the telescoped b-weight sum. In both cases the exponent is

    sum_{j<=s} [u_j x_j - u_j(u_j-1)/2]
      = sum_{j<=s} [binom(x_j+1,2)-binom(x_j-u_j+1,2)].

That is the stated difference of Smith potentials, even for paths with extreme intersection profiles.

Finally the exact Gaussian binomial divided by 2^(b(a-b)) lies between 1 and the absolute constant prod_{i>=1}(1-2^-i)^(-1); the exact Lagrangian count divided by its leading power similarly lies between 1 and prod_{i>=1}(1+2^-i). There are O(N²) high-flag factors across a chain, and at most (g+1)^O(N²) feasible flag paths. All profiles have the telescoping leading power; at least one exists. This gives the uniform bound.

## Consequences for the folded Kummer sequence

Write m for the number of independent inertia labels, N=m-1, g=1+(m-3)2^(m-2). The full character kernel has 2g positive cyclic factors, so it contains A[2]; the distinguished chain through canonical [2] comprises an arbitrary first Lagrangian in A[2], its forced next quotient giving [2], and any chain for the residual multiplier 2^(N-2). The residual f_j is old f_(j+1), and old f_1=2g. Its potential loses precisely binom(g+1,2), which is replaced by the initial Lagrangian count's leading power. Therefore **even the chains passing through canonical [2] have the same leading potential as ALL chains**, although their proportion may be tiny. Uniformly the proportion is at least 2^[-O(N² log(g+2))]. In this family it is not exponentially small on the genus scale: the log loss is O(m³).

Exact full-chain arithmetic from the general recursion:

| m | genus | decimal digits of full count | fraction through [2] |
|---:|---:|---:|---:|
|3|1|1|1|
|4|5|6|0.11436445...|
|5|17|61|0.00128199738...|
|6|49|567|0.00000368540125...|
|7|129|4655|0.00000000312380043...|

The 4655-digit genus129 full count begins 56733834887235986572052266132962817. The genus49 full count begins 44027548802262362419272640995834971. Difference from the residual counts (genus129 2122 digits, genus49 193 digits) is not an inconsistency: the former includes all earlier multiplier-two choices as well.

There is a clean Gaussian/pi correction at large m. Use the proved elementary divisors b_e=e C(m,e+1)-C(m-1,e-1). If E is a randomly selected exponent with mass b_e/(2g), then the distribution of E+1 differs in total variation by o(1) from Binomial(m,1/2): the leading binomial term is weighted by (k-1), with fluctuation O(sqrt m) around mean m/2, and the subtracted binomial has total relative mass O(1/m). The probabilities are also bounded by a fixed multiple of the corresponding binomial probabilities for m large. The central limit theorem and the elementary binomial tail bound thus apply with a dominated Riemann sum.

For j<=floor(N/2), x_j/g=1-2 Pr(E<j). With z=(m/2-j)/(sqrt(m)/2), this tends to 2 Phi(z)-1, where Phi is the standard normal distribution function. The tail loss 1-(x_j/g)^2 is bounded by C exp(-c z²). The integral is
    int_0^infty [1-(2Phi(z)-1)^2] dz = 2/sqrt(pi).
Indeed int over R Phi(z)(1-Phi(z)) dz=E[(Y-X)_+]=1/sqrt(pi) for independent standard normals X,Y; the integrand is even. Consequently
    sum_{j<=floor(N/2)} [1-(x_j/g)^2] = sqrt(m)/sqrt(pi)+o(sqrt(m)).
The linear terms in the binomials contribute only O(gm), and the count error O(N² log(g+2)) is negligible. We obtain the full-chain asymptotic

    log₂ Total = g² [m/4 - sqrt(m)/(2 sqrt(pi)) + o(sqrt(m))].

The same two leading terms hold for the subgroup of chains through canonical [2]. The Pi term comes from the actual transition of the integral binomial Smith flags, not a numerical analogy to a circle.

## Replay and archive routes

- [Integer potential replay](https://github.com/eliottcassidy2000/math/blob/23b0b0b590f42d86661fae22a1f7a70ddda7ae7a/research/code/hadamard_polarized_chain_telescoping_potential.js): every legal first profile in 90 small paired Smith types has exactly the telescoping total exponent.
- [Full count BigInt replay](https://github.com/eliottcassidy2000/math/blob/26a926a9e03164f87a3816ee9c8a7913624579c9/research/code/hadamard_full_polarized_kummer_chain_counts.js) computes every marked full chain, and the canonical-[2] proportion, through m=7.

Three archive mechanisms:
* [Euler staircase smooth binomial clock](https://github.com/eliottcassidy2000/math/blob/f12f2d539bbec3e0331b5feeb27d94f71bdd02a1/research/euler-staircase-smooth-binomial-clock-regression.md) motivates using the smooth cumulative profile of the exact integral staircase, not merely its width.
* [Tournament Kähler circulation and set mapping](https://github.com/eliottcassidy2000/math/blob/f12f2d539bbec3e0331b5feeb27d94f71bdd02a1/05-knowledge/results/tournament_kahler_circulation_and_set_mapping_20261202/README.md) distinguishes centered pairings from positional differences. Here the actual opposite flags make the leading cost telescopic, despite distinct intermediate kernels.
* [Pascal five-site central profile quantization](https://github.com/eliottcassidy2000/math/blob/f12f2d539bbec3e0331b5feeb27d94f71bdd02a1/research/pascal-five-site-subroot-central-profile-quantization.md) suggests isolating the square-root transition well below leading scale. The correction here is the explicit Gaussian loss integral.

This is marked geometric factorization arithmetic. The arithmetic descent test must still be imposed on each intermediate quotient.
