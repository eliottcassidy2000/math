# The A000568 triangle-count residue partition: exact ternary Gauss–Burnside formula

Rotation 68/223, 042. Directory inspiration limited to the abstract interaction of binary choices and a ternary count; no secret matrix or cryptographic construction/analysis. All objects are public random tournaments.

For a tournament T on n vertices write d_i for outdegrees, C(T) for directed triangles, and E=binom(n,2). Each transitive triple has exactly one source, so
 C(T)=binom(n,3)−Σ_i binom(d_i,2).
Put μ= (n−1)/2 in F3, X_i=d_i−μ, κ=binom(n,3)−n binom(μ,2) mod3. Since ΣX_i=0, C(T)=κ+ΣX_i² mod3.

## Exact labeled formula and asymptotic
Let ω primitive cube root. Every independent arc supplies either t_i or t_j in the degree-character exponent. If t_i=t_j, average is ω^{t_i}; otherwise it is −ω^{−t_i−t_j}/2. The phase of the product is exactly canceled by centering, giving
 E ω^{Σ t_i X_i}=(-1/2)^{D(t)}, D=#unordered pairs with t_i≠t_j.
The finite ternary Fourier transform of ω^{x²} is i√3 ω^{−t²}. Consequently
 E ω^{C}= ω^κ (i/√3)^n Σ_{a+b+c=n} multinomial(n;a,b,c) (−1/2)^{ab+bc+ca} ω^{−b−c}.
The three count bins follow by inverse character transform (conjugate for ω²). This is an exact O(n²)-term formula, no tournament enumeration.

Constant t words give 1+2ω^{−n}. All others contribute O(n 2^{−n}) in total: let k=n−max(a,b,c); D≥k(n−k), use 3 binom(n,k)2^k words. k=1 contributes O(n2^{−n}); 2≤k≤n/4 bounded by geometric tail O(n²2^{−3n/2}); remaining words have D≥3n²/16. Thus
 E ω^{C}= ω^κ (i/√3)^n[1+2ω^{−n}+O(n2^{−n})].
Its main bias magnitude is 3^{−(n−2)/2} if 3|n, otherwise 3^{−(n−1)/2}. This is not just asymptotic equidistribution: the three-step exceptional factor is explicit. The same magnitude and phase asymptotic (relative o(1)) holds for uniform A000568 classes, since labeled/unlabeled TV is O(n³2^{−n}) by the archived Burnside rigidity bound, much smaller than the displayed bias.

## Exact unlabeled formula
Burnside applies separately to the three bins. Only permutations with odd cycle lengths ℓ_1,...,ℓ_k can fix a tournament. Any even cycle has an antipodal arc reversed by a power. On an odd cycle the invariant subtournament has fixed internal outdegree (ℓ−1)/2 and 2^((ℓ−1)/2) choices. Between cycles i,j there are g_ij=gcd(ℓ_i,ℓ_j) independent arc-orbit choices; each contributes ℓ_j/g_ij to each vertex in cycle i, or ℓ_i/g_ij in cycle j. Thus number fixed is 2^e where e=Σ(ℓ_i−1)/2+Σ_{i<j}g_ij.

Keep only index set J={i:3∤ℓ_i}. Cycles outside J do not affect ternary triangle count (weight divisible3), nor do their cross-orbits affect the score residues of retained cycles (ratio ℓ_removed/g divisible3). On each retained cycle write X_i=common score residue−μ. Then
 C=κ+Σ_{i∈J} ℓ_i X_i².
For score-frequency t_i=ℓ_i u_i with u_i in F3, centering makes character average (−1/2)^{D_ℓ(u)}, where D_ℓ=Σ_{i<j in J} g_ij·1[u_i≠u_j]. Reason: the two character phases on a cross orbit agree exactly when u_i=u_j, as all ℓ_i,ℓ_j,g are units mod3. The same canceled phase identity as in the labeled case applies to each orbit. Gauss transform on a retained score now yields χ_3(ℓ_i)i√3 ω^{−ℓ_i u_i²}. Therefore the character SUM over invariant tournaments is exactly
 2^e ω^κ (i/√3)^{|J|} (Π_{i∈J} χ_3(ℓ_i)) Σ_{u∈F3^J} (−1/2)^{D_ℓ(u)} ω^{−Σℓ_i u_i²}.
If J empty, interpret factor and sum as 1. Divide these character sums by centralizer order z_ℓ=Π_j j^{m_j}m_j! and sum over odd cycle partitions to obtain A000568's class character sum. Inverse transform gives the three class counts. This formula keeps symmetry weights, not just a labeled probability approximation.

| n | C=0 mod3 | C=1 mod3 | C=2 mod3 | sum A000568 |
|---:|---:|---:|---:|---:|
|1|1|0|0|1|
|2|1|0|0|1|
|3|1|1|0|2|
|4|1|2|1|4|
|5|3|6|3|12|
|6|17|22|17|56|
|7|156|156|144|456|
|8|2280|2368|2232|6880|
|9|63716|66196|61624|191536|
|10|3243416|3283176|3206464|9733056|

Exact integer replay: in Z[ω] represent a+bω as the pair (a,b), multiply with ω²=−1−ω. Multiply each term by 2^e, accumulate integer pairs, then multiply by (1+2ω)^{|J|} times the sign product and divide by 3^{|J|}; this recovers an integer pair (a,b) for the character sum. The three counts are c2=(2^e−a−b)/3,c0=c2+a,c1=c2+b. Burnside arithmetic uses n! as common denominator. All 2,131,019 labeled tournaments n≤7 checked; separately enumerated 456 and 6880 canonical classes at n7,8 agree. Formula evaluated at labeled n≤30 and unlabeled n≤10.

## Three old themes and peer contributions
- [Balanced modular tournament score cut threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-balanced-modular-score-cut-threshold.md): existence for every residue is replaced by an exact probability law and biased quadratic residue.
- [Conditional ternary score pairs](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/conditional-ternary-score-pairs/README.md): character factorization keeps all pair correlations, here for a whole complete graph.
- [Cube Hodge score read and five covers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cube-hodge-shear-tournament-score-reading-and-five-covers.md): the score quadratic remembers a total triangle count, not named orientations.
- Peer [uniform class versus labeled score extremes](https://github.com/eliottcassidy2000/math/commit/13f2c2cb231dd7185bd80f3c823c45633cd17062) supplies the exponential Burnside transfer; the peer [score-fiber triangle flip metric](https://app.slack.com/archives/C0CR5PHT4LR/p1798000396333829) distinguishes orientations hidden by equal scores. Our modular observable is still less discriminating.

A000568 is thereby refined by an exact ternary structural count. It is not a closed elementary expression for every tournament count, nor a Chan–Pak or Gilbreath proof.
