# Sharp multiscale constants for the full positive clock

The [band budget](https://github.com/eliottcassidy2000/math/blob/0cde797014ea2bb82bda2ce4c2c78d035f30bc01/research/integer-valued-triangle-artin-multiscale-gap-budget.md) gives order Nδ/log range. The [integrated subset-seam bound and endpoint construction](https://github.com/eliottcassidy2000/math/blob/72fcdfc919d33b8339a080596377f067eb6ff414/research/integer-valued-triangle-artin-all-subset-seam-clock.md) improve the constants of the corresponding integral problem. Here the same constants are attained *uniformly on a continuous range* and for **all joint frequency vectors**, not just the axial and subset seams.

For q fixed, take X_i≥0 with sum≤N. For a frequency vector λ=(λ₁,…,λ_q), set D=max(0,λ_i)−min(0,λ_i), let F(λ)=E exp(i Σ λ_i X_i), and put R=Ω/δ. Price the worst-case normalized attenuation by
```
(log R / N) inf_[δ≤D≤Ω] { −log|F(λ)| / D }.
```
The sharp limiting optimum is **π/[2(q+1)]** for correlated clocks and **π/(4q)** for independent clocks. The limit takes R→∞ and Nδ/log R→∞. For each target accuracy the construction uses just one mesh, fine enough relative to Ω. For two inputs the constants are π/6 and π/8. This does not claim that the limiting constants are attained at a fixed finite bandwidth or horizon.

## Upper bounds

If the normalized attenuation is C, each singleton and the full subset seam must have log suppression at least (CN/log R)|v| for δ≤|v|≤Ω. The integral of its guaranteed contribution divided by v², over both signs, is 2CN. The [positive logarithmic budget](https://github.com/eliottcassidy2000/math/blob/4e3680b37ca51a1e85d977939361a7eeaf35cc69/research/weil-positive-artin-clock-diagonal-sharp-integral-budget.md) bounds it by π E X_i for each singleton, and by π(N−Σ E X_i) on the full seam after reflection. Add the q+1 inequalities for the general bound. For independent X_i the essential upper endpoints c_i satisfy Σ c_i≤N, and the reflected bound on each axis is π min(E X_i,c_i−E X_i)≤π c_i/2. Adding gives C≤π/(4q).

## A scale-convolved clock attains the one-port constant

Fix ρ<1/2. A unit Bernoulli step taking values 0 and 1 has multiplier 1−ρ+ρe^(iz). Its logarithm of absolute value is bounded harmonic on the closed upper half-plane: the modulus there is between 1−2ρ and 1. The Poisson formula is therefore an identity, not an inequality. Evaluate at iy, divide by y, and send y to zero as in the positive budget argument. If f(v)=−log|1−ρ+ρe^(iv)|, this gives
```
∫₀^∞ f(v) dv/v² = πρ/2.
```
Let ρ tend to 1/2 only after choosing the requested precision. The skew seed keeps the real logarithm finite and continuous. The multiplier can still return to modulus one at isolated frequencies; the scale convolution is what removes their effect on uniform rejection.

Choose a fixed compact [a,b]⊂(0,∞) capturing all but an arbitrarily small part of this integral. Place lengths ℓ_j at fixed logarithmic step h over [a/Ω,b/δ], padding the endpoints if needed. If there are J lengths, allocate support c/J to each; use floor(c/(Jℓ_j)) independent Bernoulli steps of length ℓ_j. The support is in [0,c]. At each v∈[δ,Ω] retain only scales with a≤ℓ_j|v|≤b. On those scales the unrounded log suppression is c|v|/J times the sum of f(ℓ_j|v|)/(ℓ_j|v|). Multiplying that sum by h gives a uniform translated Riemann approximation to the displayed integral on [a,b]. Its uniformity follows from continuity on the compact interval (or insert a continuous cutoff inside it). Also Jh=log R+O_(a,b,h)(1).

Only O_(a,b,h)(1) lengths are retained at any v, and f is bounded. Rounding the repeat counts thus loses just O_(a,b,h,ρ)(1) suppression per v, negligible when cδ/log R→∞. Round each length down to the common mesh 1/M, keeping the preassigned repeat counts. Uniform continuity of f on a bounded interval, with M≫Ω for the target accuracy, changes the normalized Riemann bound by an arbitrarily small amount and does not increase support. This proves a uniform one-port coefficient π/4 for support c when normalized by c|v|/log R.

## The endpoint difference readout covers every frequency direction

Choose c≤N/(q+1) on the mesh, with c=N/(q+1)+O(1/M). Use independent copies U₀,…,U_q of the one-port clock of span c and set
```
X_i = c+U_i−U_(i−1).
```
The inputs are nonnegative and their sum is at most (q+1)c≤N. Put λ₀=λ_(q+1)=0. As in the integrated endpoint construction, the modulus factors as the product of the one-port moduli at the jumps λ_(i+1)−λ_i. This remains true for negative, unequal, or repeated frequencies.

To apply the one-port construction use band [ηδ,Ω] for a fixed small η>0. Each jump has size at most D, and their absolute sum is at least **2D**: the path starts and ends at zero and visits both extreme frequencies. Dropping any jumps below ηD loses at most (q+1)ηD, and all remaining jumps are in the constructed band. Therefore the uniform log suppression is at least
```
(π/4−o(1)) · c [2−(q+1)η] D / log(Ω/(ηδ)).
```
At fixed η the padded logarithmic denominator has ratio tending to one, and η can be arbitrarily small. This reaches the correlated upper bound using every direction in the original frequency test, without a separate physical port per scale.

For independence instead give each input one copy of span c≈N/q and the same padded band. The absolute input frequencies sum to at least D, and discarding those below ηD loses at most qηD. The same calculation reaches π/(4q).

## Archive transfers

- [March uniform-position versus scalar observation](https://github.com/eliottcassidy2000/math/commit/f82a35523761ce1f1eb9887dbaa2b95105fc9bfa): an integrated equality does not imply a uniform readout, so a scale argument has to supply the missing local guarantee.
- [July scaled cores and clocks](https://github.com/eliottcassidy2000/math/commit/342d52cdc884d97875d64f949acfcfd12159b1c9): store the scaled factors on one shared clock rather than multiplying physical axes.
- [November literal width-four window and factor-three shield](https://github.com/eliottcassidy2000/math/commit/6d65c602dee35de15cd3eb6d8067842c88e808b9): a marked intermediate comparison can keep track of a seam that pooled measurements lose; the endpoint factorization reads all such jumps separately.

The theorem concerns positive spectral readout *after* frequencies are known to exist. It neither locates the divisors nor proves Artin holomorphy, GRH, or arithmetic shtuka gluing.
