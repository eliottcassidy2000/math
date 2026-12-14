# Untrimmed three-target row law and exact overlap constants

The [three-color trimmed law](https://github.com/eliottcassidy2000/math/commit/7fb67a3eb7aa2bd18bfb6125bd19c38b93c3059d) has independent Gaussian coordinates. The [untrimmed one-target law](https://github.com/eliottcassidy2000/math/commit/bb2ce67a69f0612177b26f3cadc7055478012504) computes the occupancy correction through the fluctuation scale. Combining them requires new control: the other two targets depend on p modulo the residual, and a row may carry several labels. All small rows can indeed be included, and overlaps then have nonzero explicit constants.

Use the same L=log log X, M=(log X)^A, Y=exp((log X)^ε), Z=exp(log X/L³), T=log log Z−log log Y, and uniform prime p≡1 mod 4 in [X,2X]. Now retain *every* m≤M with m≡3 mod4. Let R_i count rows carrying label i in {−1,−p,−p⁻¹} (not exclusive), and R_J count the union over any nonempty label set J. Define
```
f(V)=Σ_{m≤M, m≡3 mod 4}(1−exp(−V/φ(m))).
```

**Conclusions.** Put σ²=CT log M with C as in the one-target theorem. The vector ((R_i−f(T))/σ)_i has independent standard Gaussian limits. For every J,
```
R_J − f(|J|T) = Σ_{i∈J} (R_i−f(T)) + o_p(T),
E R_J = f(|J|T)+o(T).
```
Thus the *same* Gaussian coordinates describe all label unions, and normalization of the union of all three uses f(3T), not 3f(T). More explicitly write κ and γ as in [Erdős's centering expansion](https://github.com/eliottcassidy2000/math/blob/bb2ce67a69f0612177b26f3cadc7055478012504). It applies with V=kT for each fixed k=1,2,3 and gives f(V)=CV[log(M/V)+1−γ−κ]+o(T). Consequently:
- For any two labels the number of rows carrying both is 2CT log 2+o_p(T).
- The number carrying all three is 3CT log(4/3)+o_p(T).
- Adding the three row counts overcounts the distinct union by 3CT log 3+o_p(T).

These are actual labeled overlaps on the sampled primes, not duplicate contacts of one label.

## Transfer with bounded-row avoidance

Use the abstract Haar CRT small-modulus coordinate R and the independent auxiliary q draw as in the trimmed law. Fix a union J and at most two row indices U. Conditional on R, an auxiliary q occupies at most one m∈U (different m have distinct residues modulo q), with probability 1/(q−1) if q lies in its eligible set of target classes. The expected number of such contacts is O(L), uniformly in R and U, by Siegel–Walfisz applied to at most six classes. The same assumption holds if the two rows are queried with different label sets.

Apply neighboring Bonferroni orders near K₀L to transfer joint absence of these rows, exactly as in [Weil's two-row transfer](https://github.com/eliottcassidy2000/math/commit/ff9f2981ee7c31011602baa7b09d83ab128a8dd7) but with a conditional small coordinate. The sole common residual modulus D=lcm(U) is ≤M², independent of truncation order, and the arithmetic progression modulus is 4D times the product of at most O(L) auxiliary primes. Its size is X^o(1); there are at most D·2^O(L) reduced residue classes per term and the large auxiliary primes are determined by the modulus. Both the approximate model remainder from (O(L))^r/r! and the Bombieri–Vinogradov transfer error can be made O((log X)^−K) for arbitrary fixed K. These errors remain negligible after summing over row pairs. Thus actual first and second occupancy moments match those of the conditional model, averaged over R.

For an individual row and J, let t_J(m,R) be the number of distinct target classes. Its mean occupancy in the model is
```
1−exp(−t_J(m,R) T/φ(m)) + O((log X)^−K),
```
uniformly, by Siegel–Walfisz and the bound on squared auxiliary probabilities. Always 1≤t_J≤|J|. The expected deficit relative to f(|J|T) is O_δ(L^δ) for every fixed δ>0. To see this, for m≤L^(1−η) bound the deficit by exp(−cL^η); for larger m use the Lipschitz bound 2T/φ(m) and the coincidence probability at most 2^ω(m)/φ(m), because coincidence implies R²=1 mod m. Using 2^ω(m)≪_η m^η and φ(m)≫_η m^(1−η), the tail is O(L^(4η)) for small η; choose η after δ. This justifies the expectation formula and shows why the moving target classes do not alter the order-T saturation constants.

## Small rows only change the centers

Split at K=L^(3/2). For the lower part, conditional covariances of occupancies of distinct rows are nonpositive: q cannot select both rows, and the two-row absence product proves the sign. Hence the conditional variance is ≤K. The conditional mean can differ from the deterministic lower-part sum by a deficit at most K+o(1), whose expectation is O(L^δ). Its variance is therefore O(K L^δ)=o(L²) for small enough δ. Two-row transfer gives the same o(L²) bound for the actual lower count, for every label union. Thus its centered fluctuation vanishes on the scale T.

For higher rows, the expected number of witness collisions on the same row from distinct q's is O(L²/K)+o(1)=o(L), using the reciprocal-totient-square tail; same-q multiple-target hits have expectation o(L) by the coincidence estimate above. Thus the upper union count and the sum of the upper labeled counts differ by o_p(L) and their centers differ by o(L), with the same statement for deduplicating any one label. The high contact vector obeys the fixed-moment independent Gaussian law from the three-color proof. That argument still applies at cutoff K: the expected high contact loss from target coincidences is O(L Σ_{m>K} 2^ω(m)/φ(m)²)=o(1), and even its centered effect is o(L). Equivalently apply the trimmed conditional Poisson model directly: λ_i are asymptotically deterministic after division by L, and any fixed centered moment of their normalized shifts tends to zero by the same tail times its bounded maximum O(L²), or use weak convergence with a split cutoff exp(√L) and the just-proved two-row transfer on the intervening band. In the latter approach the band has conditional variance at most its expected intensity O(L^(3/2)), instead of its number of rows, and its conditional mean ranges by at most O(L^(3/2)) with expected deficit O(L^δ); hence it contributes o_p(L) after centering.

Combining the upper and lower parts gives the stated linear relation of centered counts. Inclusion–exclusion now yields the pair, triple and union overlap constants using f(kT). This concerns the three single-auxiliary-prime target families only, not the two-small-divisor packets or an all-prime claim.
