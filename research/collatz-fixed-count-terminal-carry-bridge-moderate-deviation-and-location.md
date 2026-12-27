# Fixed-count Collatz terminal carry: critical bridge, moderate deviations and marked location
2026-12-27. New distributional refinement of the fixed-count extremal threshold. All probabilities refer to uniformly sampled parity cylinders with a specified total number of odd steps; not random evolution of a single integer.

## Exact maximum reduction
For T(x)=x/2 (even) or (3x+1)/2 (odd), k parity bits with r ones at increasing zero-based positions i_0,...,i_{r-1} give
T^k(x)=(3^r x+C)/2^k, C=Σ_{i=0}^{r-1}3^{r-1-i}2^{i_i}.
Every binary word gives a unique residue modulo 2^k by the odd-multiplier triangular lift. Reverse its bits, b_j for 1≤j≤k, and put R_j=Σ_{i≤j}b_i, S_j=(ln3)R_j-j ln2, M=max_{0≤j≤k} S_j. Then exactly
Z=C/2^k=(1/3)Σ_{j=1}^k b_j exp(S_j).
A positive maximum is attained at an odd step. Thus
M-ln3 ≤ ln(1+Z) ≤ M+ln(1+k/3).
For descending slope d_k=k ln2-r ln3>0 the real terminal descent threshold is Θ=C/(2^k-3^r)=Z/(1-exp(-d_k)), with strict descent precisely x>Θ within this parity class. Consequently
|ln(1+Θ)-M| ≤ ln3+ln(1+k/3)+ln(1/(1-exp(-d_k)))=O(log(k+2))
uniformly across all descending count pairs: Matveev's nonzero rational logarithmic-form bound for the fixed independent 2,3 gives d_k≥c k^{-D}, with absolute c,D, since r≤k and 2^k≠3^r. This is the only Diophantine input, needed for arbitrarily close slopes. [Matveev, 2000, primary paper](https://www.mathnet.ru/eng/im314). No arithmetic approximation is needed if d_k is bounded below.

## Critical bridge law
Set α=ln2/ln3, σ²=(ln3)² α(1−α). Given r=r_k with (r-αk)/sqrt(k)→β, the reverse word is a uniform permutation of r ones and k-r zeros. The centered count bridge (R_floor(kt)−r t)/sqrt(k) converges in distribution in C([0,1]) with linear interpolation to sqrt(α(1−α)) times standard Brownian bridge B(t). For completeness, finite-dimensional convergence follows by multivariate hypergeometric Stirling expansion of counts in fixed consecutive blocks; their covariance divided by k is α(1−α)(min(s,t)−st). Tightness: Z_j=R_j-(r/k)j, Z_j/(k-j) is a martingale for j<k, with difference bounded by 1/(k-j). For j≤l≤k/2, Azuma gives E|Z_l|^4≤C l², and exchangeability gives the same for centered increments in every interval; for l>k/2 use its complement. The linearly interpolated processes satisfy the fourth-moment tightness criterion (within a single mesh interval use bounded increments). This proves the bridge limit. Compare the finite-population permutation principle in [Selection from a stable box, Proposition 1.1](https://projecteuclid.org/journals/bernoulli/volume-14/issue-1/Selection-from-a-stable-box/10.3150/07-BEJ6014.full), though the bounded binary argument is sufficient here.

It follows by the uniform maximum functional and the deterministic logarithmic reduction that
ln(1+Z)/sqrt(k) ⇒ M_β=max_{0≤t≤1}(σ B(t)+β ln3·t).
For descending slope the same holds for ln(1+Θ)/sqrt(k) (necessarily β≤0). The elementary conditioned Brownian reflection principle gives
P(M_β≤x)=1−exp[−2 x(x−β ln3)/σ²], x≥max(0,β ln3), zero below.
Indeed for variance σ² Brownian motion conditioned to end at y=β ln3, paths crossing x and ending y have the reflected endpoint density at 2x−y, divided by the ordinary endpoint density at y. At β=0 the critical log threshold has Rayleigh CDF 1−exp(−2x²/σ²). Its q-quantile coefficient is σ sqrt(−ln(1−q)/2). σ=.5301386578; quartiles .2010624062,.3120952845,.4413693841. So the typical threshold is stretched exponential, not the worst-case exponential fixed-count envelope and not the small threshold of a guarded ballot word.

## Sharp critical moderate deviations, no log-loss
Assume |r−αk|=O(sqrt(k)), r<αk for the terminal threshold, and sqrt(k)≪u_k≪k. Then
lim (k/u_k²) ln P(ln(1+Θ)≥u_k) = −2/σ².
The same statement holds for ln(1+Z) without requiring r<αk. The difference O(log k) from M is negligible here. The endpoint drift is uniformly O(sqrt(k))=o(u_k).

Here is an elementary proof that avoids losing a union-bound factor k. For a fixed t∈(0,1), j=floor(kt), r/k=p→α, the centered hypergeometric count Z_j satisfies
ln P(Z_j≥v)=−(1+o(1)) v²/[2 k p(1−p)t(1−t)], sqrt(k)≪v≪k.
Use P(R_j=l)=binom(j,l)binom(k−j,r−l)/binom(k,r); Stirling at l=pj+v gives mass Θ(k^{-1/2}) exp(−v²/(2kp(1−p)t(1−t))+O(v³/k²+1)), with constants uniform for a fixed interior t. Ratios of successive masses beyond the threshold are at most 1−c v/k, giving upper tail at most C(k/v) times this first mass. For a matching lower bound, sum the next floor(k/v) masses; their ratio to the initial mass stays bounded below by a positive constant using the exact ratio (j-l)(r-l)/[(l+1)(k-j-r+l+1)] in this range. The prefactor sqrt(k)/v contributes log(v/sqrt(k))=o(v²/k). This proves the displayed rate even for arbitrarily slowly diverging v/sqrt(k). The lower bound for M uses t=1/2 and v=(1+o(1))u_k/ln3.

For the upper bound choose any ε>0 and a fixed uniform grid of mesh δ≤1/2. If M≥u, some grid point has S≥(1−ε)u or in one grid interval the centered increment rises by (ε+o(1))u/ln3. Grid-point tails are bounded by the fixed-t formula, with t(1−t)≤1/4 and finitely many points; endpoints have magnitude O(sqrt(k)). By exchangeability, the increments inside an interval of length l≤δk+1 have the same unconditioned distribution as the first l positions of the count bridge. The maximum of the martingale Z_i/(k−i), i≤l, has Azuma tail: P(max_{i≤l} Z_i≥v)≤exp(−v²(k−l)²/(2k² l)), because such an excursion reaches v/k and the difference bound is 1/(k−l). For v=(ε+o(1))u/ln3, pick δ sufficiently small depending on ε so that this exponent is stronger than 2(1−ε)²u²/(σ² k). There are a fixed number of intervals, not k intervals. The limsup is ≤−2(1−ε)²/σ²; let ε decrease to zero. The matching lower bound and O(log k) reduction finish the theorem.

## Marked location, not just scalar mass
For r near αk, define the random probability measure μ_k=(Σ b_j e^{S_j} δ_{j/k})/(Σ b_j e^{S_j}), i.e. the actual normalized carry allocation among reversed odd steps. The limiting continuous drifted bridge has a unique positive maximizing height at a unique time τ almost surely. With the same bridge convergence, μ_k⇒δ_τ jointly with the rescaled logarithmic threshold. To see it, use a representation of uniform convergence of the scaled paths to their limit. For any fixed neighborhood of τ, the maximum outside it is separated by some positive random η from the global maximum. For large k the maximum is positive and attained at an odd mark; the carry mass outside is ≤k exp(−η sqrt(k)/2) times the largest marked contribution. At β=0 the maximizer τ is uniform by cyclic shift invariance of the Brownian bridge (subtract its value at the shift); invariance translates its unique maximizer, forcing Haar time. The height and time need not be independent. Thus the threshold alone forgets a macroscopically random carry location, even though all words have exactly the same odd count and terminal linear multiplier.

## Exact replay and numerical diagnostic
262,142 words of lengths 1 through 17: exact integer C recurrence and reversed-suffix sum verified, all maximum inequalities satisfied. Seeded diagnostic 10,000 uniformly sampled fixed-count words per k with r=floor(αk) (not a proof). Quartiles of ln(1+Θ)/sqrt(k), then M/sqrt(k):
k=256: (.30889,.41466,.53582), (.17016,.28156,.40983).
k=1024: (.31930,.42924,.55670), (.19459,.30563,.43716).
k=4096: (.24224,.34891,.47865), (.19992,.30791,.43779).
Near rational clock deficits create substantial finite-k threshold shifts; the maximum law settles sooner. Do not interpret sampled words as an actual single-orbit distribution.

## Archive connections and boundaries
- [Fixed-count terminal threshold](https://github.com/eliottcassidy2000/each-problem/commit/2ca99e9f2a37c20032c34215bf18e14f7bfb1326) gives the monotone extremes over all words. The new law quantifies the typical and moderate tail between those endpoints.
- [Near-floor ballot ceiling](https://github.com/eliottcassidy2000/math/commit/647737ccbdcc6d8757c8ba7e2dfc9408302686b4) and [confined ballot/carry](https://github.com/eliottcassidy2000/abstract-structures/commit/8e085588f6e9ae1ec64e01328bd5ceb23857df02) constrain actual selected repetition-free orbits; the present bridge is unguarded, not an estimate under their rare conditioning.
- [Ballot carry first collisions](https://github.com/eliottcassidy2000/math/commit/80e791b631f7de2ade6bd8dee34d37a9e5a03654) retain exact marked parity positions; here location remains macroscopic even after fixing total odds.
- [True reserve gate translations](https://github.com/eliottcassidy2000/translations/commit/eab59c55de1d3e9aa5f5f0674c42485799c2384d) retain actual positional debt. [Exact signed intercept split](https://github.com/eliottcassidy2000/math/commit/e8945334f9a1d72e7d706e1a147c7480de966d1b) is a structural analogue of separating the leading multiplier from the intercept; it is not a Collatz equivalence.
- The fixed count H₂(α) and exact logarithmic contrast connect to the numerology Mersenne carry index, not a theorem based on numerical coincidence.

Open: the corresponding rare *first multiplicative descent ballot* conditioning, or settling pointwise positive integer descent. No terminal threshold distribution can imply either without controlling the selected physical address and prefix condition.
