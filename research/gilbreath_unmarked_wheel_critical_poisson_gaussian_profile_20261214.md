# The unmarked growing-wheel endpoint has a Poisson–Gaussian critical profile

The [unmarked cutoff](https://github.com/eliottcassidy2000/math/commit/984a1c9a2717b264c0d12c6106c87051b0cc8965) places the transition at order sqrt(n) log n / log log n. The [marked local limit](https://github.com/eliottcassidy2000/math/commit/d5a99ee3dd7b5cd6f10386f6d958db8baf250c6d) gives the Gaussian endpoint envelope inside one wheel block. Forgetting the wheel *does not* give that marked wrapped-normal profile. Instead there is a Poisson sampling law for the Gaussian envelope.

Use the [independent-retention growing-wheel model](https://arxiv.org/html/2612.17568v1), the same typical starting-success conditions, and the same **interior central window** condition as in the marked local limit. Let Q=2Q0 be the wheel in that block, rho=φ(Q0)/Q0 the odd-candidate density, and Σ=√V_* log x_* the physical endpoint standard deviation in the local limit. Take modulus M=2^k with
```
                   M/(rho Σ) → λ in (0,∞).
```
Then the total variation from uniform odd residues tends to
```
        (1/2) E | λ ∑_(u in Πλ) φ(u) − 1 |,
```
where Πλ is a homogeneous Poisson point process on R of intensity 1/λ and φ is the standard normal density. The limiting likelihood ratio is a Poisson sum of Gaussian contributions, not a Gaussian residue law. The assertion is at a constant ratio with the **actual** local rho and Σ. It does not assume a critical window lies inside a single block at every dyadic epoch or claim the same law on actual primes.

## 1. Turn uniform odd residues into a random translated wheel

Write z(x)=(x−x_*)/Σ. By the marked local limit, up to o(1) in summed absolute probability error, probability mass at an eligible x is
```
                    [2/(rho Σ)] φ(z(x)).
```
Indeed a complete wheel has d=rho Q/2 survivors. Push this approximation to residues modulo M. With an odd a drawn uniformly among the M/2 possible residues, the likelihood ratio against that uniform law is approximated in mean absolute error by
```
   (M/(rho Σ)) ∑_(t∈Z) φ((a+Mt−x_*)/Σ) · 1_(gcd(a+Mt,Q0)=1).
```
Choose one integer t0 common to all a with |Mt0−x_*|≤M. The mesh M/Σ is asymptotic to λ rho, so changing the Gaussian location offset by the bounded fraction (a+Mt0−x_*)/M affects only o(1) in scaled position. In a fixed compact window it changes the expected total weight by o(1), as the expected number of candidates there stays bounded. Since M is a power of two it is invertible mod Q0. Reindex j=t−t0; the eligibility test becomes gcd(T+j,Q0)=1 for T=(a+Mt0)M^(-1) mod Q0. As a runs over the odd residues, T cycles modulo Q0, because step two is invertible. Its TV from uniform is O(Q0/M)=n^(−1/2+o(1)); this can also be multiplied by the O(1/rho) deterministic bound for the number of sites in a compact window. Thus for the limit it suffices to use a uniform translated reduced-residue lattice, observed at mesh s=M/Σ. Its expected intensity is rho/s→1/λ.

## 2. Box factorial moments give the Poisson limit

Here is the needed rectangular variant of the classical [Gallagher singular-series average, as developed in Kuperberg](https://doi.org/10.1093/qmath/haad030), with a short proof for this regime. Let H=1/s, so H→∞ and H is of order the logarithm of the growing sieve cutoff. For k specified distinct integer shifts j_1,…,j_k in fixed boxes of side lengths comparable to H, the joint probability of all being units at a uniform translate is
```
 rho^k ∏_(odd primes ℓ | Q0) (1−ν_ℓ/ℓ)/(1−1/ℓ)^k,
```
where ν_ℓ is the number of distinct shift residues mod ℓ. This follows directly by CRT. Truncate the normalized product at B=η log H, with sufficiently small fixed η>0, so the product of those small primes is ≤H^(1/2) by Chebyshev's elementary prime-product estimate. For distinct shifts, the product over primes >B is 1+o(1) **uniformly**: away from divisors of Δ=∏_(i<j)|j_i−j_j|, each logarithmic factor is O_k(ℓ^−2); on divisors of Δ it is O_k(1/ℓ). The latter total is O_k(log H/(B log B))=o(1), by maximal count of such prime divisors and log Δ=O_k(log H). If a small factor vanishes, both normalized products vanish exactly. The sieve cutoff exceeds B in this regime.

Averaging the small-prime product over complete residue classes in each box gives exactly one: for each prime, condition on the avoided translation class and average independent uniform shift residues. CRT gives the product of these averages. Replacing complete periods by the actual boxes costs o(1), since their side lengths are order H, the common period ≤H^(1/2), and the factor is bounded by O_k((log B)^k). Removing diagonal tuples costs o(1) by the same bound. This proves convergence of every joint factorial moment for counts in fixed disjoint bounded intervals to those of independent Poisson variables of means equal to interval length divided by λ. The Poisson law is moment-determinate; the moment bounds give tightness and convergence of the point process on compact windows. This applies unconditionally to the reduced-residue translate, not to consecutive primes.

## 3. From counts to the TV profile

The Gaussian is continuous. On compacts, the point-process convergence gives convergence in distribution of the weighted sum, using approximation by step functions or the compact point-process mapping. Tails outside a large compact have uniformly small expected weight: at every mesh index the inclusion probability is rho, and the resulting weighted Riemann sum is bounded by a Gaussian tail. The law of the likelihood ratio therefore converges to the asserted Poisson sum times λ; the latter has mean one by integration against intensity 1/λ. The nonnegative likelihood ratios have mean one, so convergence in distribution with equality of limiting means gives uniform integrability and convergence of E|ratio−1|. This proves the formula for total variation.

The limiting TV is strictly between zero and one: the Poisson sum is positive almost surely and nonconstant, with variance λ∫φ². As λ→0 its variance forces the profile toward zero. As λ→∞ Poisson points avoid a growing compact with probability tending to one while outside-tail weight tends to zero in expectation, so the profile tends to one. Thus the Poisson law joins the published two extremes without equating the marked and unmarked transitions.
