# Weighted star sieve through the exceptional-character range

Let H(r) be the minimum maximum label of an induced square-sum subdivided r-star with center 2. There is an absolute c>0 such that for sufficiently large r
```
16r²/9 − O(r) ≤ H(r) ≤ 16r²/9 + O(r² exp(−c(log r·log log r)^(1/3))).
```
This upgrades [the exact weighted pair identity and fixed-logarithmic rates](https://github.com/eliottcassidy2000/math/blob/82e3b218a6feff3e418576ac9ed0b890e9a316f4/research/square_sum_center_two_weighted_gap_moments_all_log_rates_20261214.md). Higher moments are not needed for the sharper rate. The extra input is to retain the possible exceptional character as a named mark, then choose the gap class with its favorable sign. We use the same induced labels and sharp lower packing as the [center-two theorem](https://github.com/eliottcassidy2000/math/blob/ea90b44964f5357d20b2ae6ea984e641c7689211/research/square_sum_center_two_subdivided_star_sharp_16_over_9_erdos_20261214.md).

## A prime gap bank with exponentially accurate pair comparisons

Set U=(log M·log log M)^(1/3), Q=exp(U²), L=exp(U/100), Z=2LQ. By the uniform prime number theorem retaining the exceptional term (e.g. [Drappeau–Fiorilli, equation (1.4)](https://londmathsoc.onlinelibrary.wiley.com/doi/full/10.1112/tlm3.12030)), there is at most one marked primitive real character χ₀ of conductor f, with real zero β, in the applicable range. After partial summation, uniformly for Q≤y≤2Q and v≤exp(δU), the prime count up to y in a reduced class b mod v is
```
[Li(y) − 1_(f|v) χ₀(b) Li(y^β)]/φ(v) + O(Q exp(−c₀U))
```
for absolute positive c₀,δ; the exceptional term is omitted if there is no such character. One may take the possible exceptional character for the scale 2Q and use the same cutoffs throughout. The theorem follows from the usual uniform character explicit formula and the Landau–Page uniqueness; the exceptional character is not assumed absent. Take a small fixed a>0 such that 4a<min(δ,c₀). Put D₀=exp(aU).

Start with W₀=48 (the mod-16 contact data and prime 3). If f≤exp(2aU), set W=lcm(W₀,f); otherwise W=W₀. When W=W₀ the exceptional conductor, if any, is too large to divide Wd for d≤D₀ and large M. When f is included, for every admissible target class t mod W choose a reduced gap class b mod W as follows. Fix its modulo 16 component as in the square-sum proof. At every odd prime ℓ|W forbid only q≡−2t mod ℓ among the ℓ−1 units. In addition ask that χ₀(b)=−1. These constraints coexist: an odd prime ℓ≥5 dividing the conductor has both quadratic sign classes of size ≥2, and at most one of their residues is forbidden. Choose the sign at one such prime after the other choices. A primitive real character with no such prime has conductor dividing 24; the finitely many fixed conductors are not exceptional for all sufficiently large Q. The powers of two in a real primitive conductor divide 8, so the prescribed mod-16 component determines that part without additional conflict.

Let n be the number of primes q∈[Q,2Q] in the chosen class. The common numerator of its prime-count main term is comparable to Q/log Q: either it is the ordinary Li increment, or the exceptional increment is **added** and nonnegative, bounded by the ordinary increment up to an absolute constant. For d≤D₀, squarefree and coprime to W, all reduced classes mod Wd lying over b have exactly the same main-term numerator. Hence uniformly in q from the gap bank,
```
# {q′ in the gap bank: q′ ≡ q mod d}
    = n/φ(d) · (1 + O(exp(−c₁ U)))
```
with an absolute c₁>0. Here Wd≤48 exp(3aU), so the prime-count error is relatively exponentially small. In particular the bank is large, and the estimate does not require any bound on the distance of β from 1. The choice of the actual residue class, not the deletion of the exceptional case, makes the pair comparisons uniform.

## Weighted moment in the finite CRT model

Use only primes ℓ≤Z not dividing W for the remaining sieve; all primes dividing W have already been handled by the target/gap class. They are <Q. Write a_ℓ=(ℓ−2)/(ℓ−1) and J=∏ a_ℓ. Weight the passing gap count by ∏_{ℓ|t}a_ℓ over remaining sieve primes. The weight is positive and does not change the zero set. For a local unit gap, the first moment is a_ℓ; the local two-gap mean for distinct named q,q′, apart from ℓ=q or q′, is (ℓ−3+a_ℓ²+1_(q≡q′ mod ℓ))/ℓ. The exceptional coordinates q,q′ change these normalized products only by O(Q^(−2)). This is the same elementary formula as in the named weighted proof.

Normalize the base local pair factor to the product C=∏(ℓ−3+a_ℓ²)/ℓ. Then the pair expansion is a positive divisor sum over d|q−q′, with squarefree coefficient h(d)=∏_{ℓ|d}(ℓ−3+a_ℓ²)^(−1). For d≤D₀ insert the relative class estimate just proved. Its product main term extends to all d for an upper bound, and satisfies the exact identity
```
C ∏ [1 + 1/((ℓ−3+a_ℓ²)(ℓ−1))] = J².
```
For D₀<d≤√Q, Brun–Titchmarsh for Wd together with n≫Q/(φ(W)log Q) gives O(n/φ(d)) possibilities for q′ at fixed q and d. Use h(d)/φ(d)≪d^(−3/2) to bound the averaged tail by O(D₀^(−1/2)). For d>√Q at a fixed pair with q′≠q, elementary divisor bounds give O(Q^(−1/4)) in the divisor sum. The contribution from equal q,q′ to the normalized second moment is O(1/(nJ²)), negligible. Also J≫1/log Z by the Mertens product. Thus the relative CRT variance is O(e^(−c₂U)) for absolute c₂>0.

## Give the physical interval the same variance

In every target class mod W, the first and second weighted named-gap observables are products of local factors 1−f_ℓ(t): 0≤f_ℓ≤1 on at most three named residues per prime. Take consecutive Bonferroni depths about T=U/(100 log U). The sum of the local means is O(log log M). The next elementary symmetric sum is at most (C log log M/T)^(T+O(1))=O(e^(−c₃U)) because log(T/(C log log M))=(1+o(1))log U. All squarefree moduli in these truncations are ≤Z^(T+1)≤M^(1/4) eventually: log Z∼U² and U³/log U∼3 log M. Their rounding errors sum to O(M^(1/4)(1+log M)²), by 3^ω(d)≤τ₃(d). Dividing by the number of physical target indices in one class, comparable to M/W, makes this M^(−3/4+o(1)). Normalizing by J² also costs only exp(o(U)). Thus Chebyshev on the actual physical interval gives failure fraction O(e^(−c₄U)), uniformly over target classes.

Discarding roots below M/L loses an exponentially small fraction on the same scale. Good roots have q>L and q≤2Q, as needed for the original contact proof; leaf height is O(MQ+Q²)=o(M²). Counting the three-quarters port family, then discarding excess whole arms, proves the bound. This does not yet improve the free-center rate: in the [free-center proof](https://github.com/eliottcassidy2000/math/blob/e7d3c4798dca0632c3b2c80bd165b685c65a6ea7/research/square_sum_free_center_quantitative_shell_sieve_20261214.md) the limiting loss comes from avoiding port–port contacts, not from finding private leaves.
