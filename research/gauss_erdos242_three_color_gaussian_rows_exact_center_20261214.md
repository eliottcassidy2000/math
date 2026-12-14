# The three legal near-quarter row certificates have independent Gaussian limits

[Shannon's single-antipode Gaussian law](https://github.com/eliottcassidy2000/math/commit/77cd1dc1b9ddf80b97640cfb9d0a9d0f86e1bd3d) and [Euler's three-target sum law](https://github.com/eliottcassidy2000/abstract-structures/commit/d92048c815575f7aecb6aece4b6544d33caa9fdc) count distinct marked first denominators near p/4. Here the legal targets −1, −p, and −p⁻¹ are retained as labels. Their row counts fluctuate **independently** in the Gaussian limit. Disjoint fixed log-residual bands also have independent limiting increments. We give a deterministic center with error o(fluctuation scale), not just its leading asymptotic.

## Setting and result

Sample the prime p uniformly in [X,2X], p≡1 mod 4. Fix 0<ε<1, A>0. Set L=log log X, Y=exp((log X)^ε), Z=exp(log X/L³), M₀=exp(√L), and M=(log X)^A. Rows have M₀<m≤M with m≡3 mod 4, first denominator x=(p+m)/4, and a prime Y<q≤Z dividing x. Attach the label i∈{0,+,−} if q modulo m is, respectively, −1, −p, −p⁻¹. These give legal complementary divisors of (px)² as in [Euler's certificate](https://github.com/eliottcassidy2000/abstract-structures/commit/60485299b7c0749f3a6bb286ad95bcd56c323b81). Let R_i count distinct labeled rows. Tie-breaking on a row with more than one label does not alter the limit.

Put C=¼∏_{ℓ odd prime}(1+1/[ℓ(ℓ−1)]) and
```
μ_X=C (A L−√L)((1−ε)L−3 log L).
```
Then ((R_i−μ_X)/√μ_X)_i converges to three independent standard Gaussian variables. More generally partition [0,A] into finitely many fixed bands [a,b] and use the eligible m with (log X)^a<m≤(log X)^b, retaining the common lower cutoff M₀. The counts indexed by both band and label have independent Gaussian limits at the same normalization, with the center on a band given by C((b−a)L−1_{a=0}√L)((1−ε)L−3 log L). Endpoint choices of individual m make no difference.

## Fixed-moment model with rare collisions

For the proof take T to be the lcm of eligible residuals only as an **abstract finite probability space**. Draw R uniformly in (ℤ/T)×; it represents the simultaneous small residual coordinates of p. Independently for each q draw a uniform nonzero residue U_q mod q. A contact for m occurs when U_q=−m. For sufficiently large X, q>M; this lets a fixed q contact at most one m. The three target classes for a given m are functions of R mod m. Optionally choose only the first label if the targets coincide.

Any fixed mixed factorial moment of contacts with this priority rule expands into sums over distinct q's and row choices. Every term factors into a condition on R modulo D=lcm(m_1,…,m_r) and specified residue classes of U_q. The actual prime model conditions on p modulo 4D∏q. All those moduli are X^o(1). Their large prime factors uniquely recover the unordered list of q's because q>M, so a modulus is represented by at most r!M^r row choices; there are additionally at most D≤M^r residue classes per such choice. Thus applying [Bombieri–Vinogradov in the prime-counting form recorded in Maynard's notes](https://warwick.ac.uk/fac/sci/maths/people/staff/box/bounded_intervals_containing_primes.pdf) absorbs the total M^(2r) loss by its arbitrarily large log-saving exponent. After normalizing by primes p≡1 mod 4, the error in each fixed mixed moment is O((log X)^−K) for arbitrary fixed K. In particular T itself never goes into an arithmetic progression modulus. The occasional overlap between the targets is handled *inside* the small-D condition, not by dropping entire row classes.

Conditional on R, the labeled contacts at each q form one categorical draw with total success probability ≤M/(q−1). The law of the vector over all q is within O(Σ_{q>Y}(M/q)²)=O(M²/Y) of independent Poisson components with conditional means λ_i(R), by coupling each categorical draw to independent Poisson variables of its category means and summing the per-draw O((M/q)²) errors. The same approximation works for any fixed moments: expanding factorial moments, the terms with repeated q cost O_r((1+L²)^r M²/Y), since the largest sum of all intensities is O(L²).

Uniform Siegel–Walfisz over m≤M and Y lower endpoint gives, for every allowed residue a modulo m,
```
Σ_{Y<q≤Z, q≡a mod m} 1/(q−1)
 = W_X/φ(m) + O((log X)^−K),
 W_X=log log Z−log log Y=(1−ε)L−3log L.
```
The power K can absorb the sum over m. Before imposing priority, every label mean is therefore λ_* = W_X Σ 1/φ(m) to that uniform error. The expected loss to priority is at most a constant times
```
L Σ_{m>M₀} 2^{ω(m)}/φ(m)² ≪ L exp(−c√L).
```
Indeed label coincidences imply R²=1 modulo m; m is odd, so exactly 2^{ω(m)} unit classes have this property. The last tail bound follows from 2^{ω(m)}≪δ m^δ and φ(m)≫δ m^(1−δ) for any fixed small δ. As every loss is at most O(L²), all fixed moments of the loss are smaller than any negative power of L. The conditional Poisson means can therefore be replaced by λ_* in the normalized centered moments. The finite-dimensional independent Gaussian limit follows from the independent Poisson moments and moment transfer; no independence assumption on actual primes remains.

Finally a repeated q cannot tag two rows even before priority. For the same row with two different witness primes, the expected number of pairs is at most O(L² Σ_{m>M₀}φ(m)^(−2))+o(1)=o(1), uniformly conditional on R in the model and transferred by the same two-factor sieve moment. Repeated labels on a single witness have probability o(1) by the priority loss estimate. With probability 1−o(1), therefore, contact counts are precisely the distinct labeled row counts.

## Centering to the fluctuation scale

Use m/φ(m)=Σ_{d|m} μ(d)²/φ(d). For odd d the condition m≡3 mod 4 prescribes one class for m/d modulo 4. Its harmonic sum up to y is ¼log y plus a class-dependent constant plus O(1/y). Summing with weights μ(d)²/(dφ(d)) gives
```
Σ_{m≤H, m≡3 mod 4} 1/φ(m) = C log H + C₀ + O(H^(−c))
```
for some fixed c>0: the tail of the absolutely convergent Dirichlet convolution and the weighted O(d/H) errors both have polynomial savings, e.g. using φ(d)≫d^(3/4). The constants cancel across the band because its lower endpoint tends to infinity. Thus λ_* differs from the stated deterministic center by o(1). In the whole window, one may equivalently use
```
C A(1−ε)L² − C(1−ε)L^(3/2) − 3 C A L log L
```
as center, since the dropped term is o(L), the fluctuation scale. Merely using the L² term does not give the centered Gaussian statement for this cutoff.

Three archive transfers: [physical tournament count sieve](https://github.com/eliottcassidy2000/math/commit/9e1c0e5ad7f80c6a5bba5d1484d6a5773e5f5d77) for keeping physical witnesses distinct from covered residues; [changed-contact aliquot constructions](https://github.com/eliottcassidy2000/math/commit/c0b03ff8a9e591ef125b9bc217a8654b52ca6043) for preserving the type of a contact before summing; [Gaussian rotation flags](https://github.com/eliottcassidy2000/math/commit/cd76cb416b25ef8019bfc8bf63ae15918bb1046e) for separating a conditional source restriction from limiting fluctuations. None is an imported implication.

This gives information about the distribution of marked single-prime certificates inside a prescribed window. It does not count every Erdős–Straus representation, extend the square-divisor sieve to an all-prime theorem, or resolve Erdős #242.
