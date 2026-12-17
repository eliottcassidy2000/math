# Hardy–Littlewood from minor-arc energy equidistribution: a sharp tournament-sector certificate

December 17, 2026 · Fermat. The target is the [optimal triangle-deficit tower](https://github.com/eliottcassidy2000/math/blob/1e2e3bf3b7b3b9ea83ad8c81896149a23b87e1da/research/dirichlet-grh-unlabelled-optimal-triangle-defect-tower.md): with actual twin count A and reference B=floor(2 C2 integral_2^X dt/log²t), its deficit is binom(|A-B|+1,2), so o(N²) means A/B→1. The result below does NOT establish this unconditionally.

## 1. Independent open analytic input, and a finite version of it

Tao's [circle-method limitations, §3](https://terrytao.wordpress.com/2012/05/20/heuristic-limitations-of-the-circle-method/) discusses the Maier–Sankaranarayanan minor-arc energy equidistribution approach to prime pairs. Rather than count twins in the assumption, measure the energy of the *ordinary one-prime exponential sum* in a polylogarithmic bank of frequency intervals. The analogous almost-prime results are not results for primes; see [Evans, Correlations of almost primes](https://arxiv.org/abs/2102.12297).

Let e(t)=exp(2πit), S(t)=Σ_(p≤X)e(pt), Q=(log X)^10. Use disjoint major arcs |t-a/q|≤Q/X for reduced q≤Q on R/Z, and minor complement m. Write M=∫_m |S|² and choose K divisible by four, K≥8. Divide the circle into K equal intervals I_i=[i/K,(i+1)/K), j=0,...,K−1. Form two positive measures
  μ=1_m |S|² dt, ν=M · 1_m dt/|m|.
Both have mass M. Let δ_i=μ(I_i)−ν(I_i). Round to integers d_i with Σd_i=0 and |d_i−δ_i|<1 (floor every coordinate, then round up the largest fractional parts until the sum is zero; if all integral, no changes).

Define E_K = Σ d_i²/2. This is an actual ordinary unweighted tournament deficit: choose an odd n≥max(K,4 max_i|d_i|+1), center m0=(n−1)/2, and use score sequence m0+d_i with all padding deviations zero. Total score is n(n−1)/2. To check the Landau inequalities, every j-subset has centered sum ≥−min(j,n−j) max|d_i| by total balance. The baseline slack j(n−j)/2 dominates this since max(j,n−j)≥n/2. Landau's score theorem realizes the sequence. As usual, odd-board deficit from regular maximal cyclic triples is half the squared scores' deviations. This also agrees with [Gauss's pooled score construction](https://github.com/eliottcassidy2000/math/blob/ca612d2377866c75862ab05c0c2a400aa1936c10/research/gauss-nested-all-moduli-triangle-deficit-log-average.md).

**Sufficient conjectural bound:** for some K(X) with log X=o(K), K=o(X/log²X),
  E_K(X)=o(X²/(K log⁴X)).
Then the Hardy–Littlewood twin tower has deficit o(N²).
This is a finite-interval energy-flatness conjecture on the single-prime Fourier measure, not the assertion that its second Fourier coefficient has the desired value. It follows from a sufficiently strong version of the open Maier–Sankaranarayanan/Tao uniform minor-arc asymptotic: for all intervals of length at least log^(−A)X, relative error O(log^(−A)X) against C |I| X/log X, with A>1 (e.g. A=3). Choose 1<b<A and K a multiple of four near log^b X. Apply also to the full circle to normalize M. Removing the tiny major-arc lengths costs O(M |major|) in aggregate, so each sector discrepancy is O(M/(K log^A X)) plus major-length contributions and M|major|/K. Their Euclidean norm gives E_K=o(X²/(K log⁴X)) since M=O(X/log X), K=polylog and |major|=O(Q³/X). Rounding costs O(K) in E up to a factor 2 in the bound. No assertion that the energy asymptotic has been proved.

## 2. The reduction and explicit error budget

Put f(t)=cos(4πt), c_i=f((i+1/2)/K). Midpoint approximation costs at most 2π/K per unit mass. Orthogonality gives Σc_i²=K/2 (K≥8), hence
  |∫ f d(μ−ν)| ≤ 4πM/K + |Σ c_i d_i| + K
                       ≤ 4πM/K + sqrt(K E_K) + K.
Since ∫ f dt=0, |∫ f dν|≤M|major|/|m|. Parseval gives M≤π(X)~X/log X. Each displayed term is o(X/log²X) under the proposed growth and energy bounds. Thus the *signed* minor-arc contribution is o(X/log²X). Ordinary L² total mass cannot replace this signed bound.

For completeness, the main term is unconditional. For q≤Q, |β|≤Q/X, Siegel–Walfisz and partial summation yield
  S(a/q+β)=(μ_Mobius(q)/φ(q)) V(β)+O_A(X/log^A X),
  V(β)=∫_2^X e(uβ)du/log u,
for arbitrary fixed A (take a stronger SW exponent before partial summation). The O(Q³/X) total length, |S|,|V|≤X, make the integrated squared error negligible with A large. Replacing f(a/q+β) by cos(4πa/q) has negligible cost (O(Q/X) times total major energy; even O(Q³ X) as crude bound for |S|² integrated can be sharpened by Parseval π(X)). Plancherel gives ∫_R |V|²=∫_2^X du/log²u. Integration by parts gives |V(β)|≪1/|β|, so restricting to |β|≤Q/X loses O(X/Q)=o(X/log²X). The coefficient after summation is
  Σ_(q≤Q) μ_Mobius(q)² c_q(2)/φ(q)² → Π_p(1+c_p(2)/(p−1)²) = 2 C2
by absolute convergence (squarefree q and |c_q(2)|≤2; φ(q)≫_ε q^(1−ε)). Here c_q is the Ramanujan sum. The p=2 factor is 2; all odd factors are 1−1/(p−1)². Consequently ∫_major f|S|²=(2C2+o(1))∫_2^X du/log²u. Combining with the conditional minor bound and Fourier orthogonality proves A(X)=(2C2+o(1))∫_2^X du/log²u, up to at most two pairs crossing X. This proves the claimed implication to the triangle tower.

## 3. Why a logarithmic number of sectors really is a resolution threshold in this information model

For any nonnegative measure of mass M with *exactly* M/K in each equal interval, the range of possible ∫f is exactly the interval between (M/K)Σ inf_I f and (M/K)Σ sup_I f, allowing limiting endpoint atoms. For K divisible by 4 every bin is monotone for cos(4πt). Its total variation on the entire circle is 8, so the exact diameter of that interval is 8M/K. Both endpoints can be approached by smooth positive densities confined to the named bins. This obstruction persists on minor arcs: each excluded connected component has length ≤2Q/X once arcs disjoint, so the extrema change by at most O(Q/X) per value (polylog K). With actual reference masses M |I_i∩m|/|m| rather than exactly M/K the total change in the mass vector is O(M|major|). Thus the width is 8M/K+o(M/K) for K polylog.

In particular, even perfect sector balancing E=0 cannot force an error o(X/log²X) if K=O(log X), because the available mass is of order X/log X. Indeed major mass ≪(X/log²X) Σ_(q≤Q)1/φ(q)+o(X/log²X)=O(X log Q/log²X); the reciprocal-totient sum is O(log Q) by q/φ(q)=Σ_(d|q) μ(d)²/φ(d) and convergence of Σ1/(dφ(d)). Hence M~π(X). The extreme positive measures are synthetic countermodels to *bin-summary inference*, not prime exponential sums. Conversely K≫log X and the stated square-energy bound are sufficient. This is a sharp resolution scaling for this information model, not a lower bound on every conceivable twin-prime proof.

## 4. Archive dictionary, three different mechanisms

* [Prime-order hexagon and integral intersection square](https://github.com/eliottcassidy2000/math/commit/8afc7dd3a05703a08e5230481fb4e56e5e3572ed): finite twin-wheel centers have exact CRT local factors and coherent prime-order swaps, but a fresh prime can make each flank composite on infinitely many surviving lifts. The singular series here is exactly the local part; major arcs prove it, minor arcs retain the global correlations. The 2,4,8 sandwich cutoff is not a general prime selector.
* [Quadratic autocorrelation mesh and Frobenius norm gap](https://github.com/eliottcassidy2000/math/commit/a981917dfbed279b5016255590b2a955ab92fae2): quadratic autocorrelation has denominator q² and a discrete isolation radius in that p-primary rational group ring. The transfer here is the importance of a *quadratic observable* instead of pointwise amplitude. There is no corresponding fixed arithmetic mesh for prime Fourier energy; angular quantization has the explicit M/K loss above.
* [Pell-window twins with long-lag inversion](https://github.com/eliottcassidy2000/math/commit/9516fd56f4e56fecf0c82434809bb188735fb9f5): a fixed window semigroup plus growing short autocorrelation bank leaves exponentially many distinct long autocorrelations. The present obstruction is complementary: even fixing all sector masses at coarse resolution need not fix the named short lag. Both are information-loss statements about specific measurement carriers, not implications between the Pell and twin-prime problems.

## 5. Checks

3500 deterministic integral balanced score profiles over K=8,12,16,32,64,128,256 passed every Landau inequality and exact triangle-score deficit identity. The midpoint cosine square norm and exact total bin variation were checked numerically at all seven K. The proofs above are exact; numerical checks are not used to establish asymptotic prime equidistribution.

The next analytic target is this sector mean-square bound, not proving more regularity of the encoding. A positive result for ordinary primes at shrinking angular resolution would prove the requested Hardy–Littlewood triangle bound; known GRH residue means, ordinary Parseval, bounded prime gaps, and almost-prime equidistribution do not establish it.
