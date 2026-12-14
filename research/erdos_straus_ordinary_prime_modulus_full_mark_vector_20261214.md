# The full two-mark Type II vector transfers from Haar units to primes

Fix m≥4. Let L=log log X and set z=exp(log X/L²), for sufficiently large X. For each prime q≤z with q≡−1 (mod m²), look at the ordinary Type II row Y=(q+1)/m. Mark it **+** when the prime p satisfies p≡−m (mod q), **−** when p≡−m⁻¹ (mod q), and **0** otherwise. The two nonzero marks are distinct. Both are genuine doubled Type II rows for X<p≤2X once X is large: write S=(q+1)/m², so the ordinary divisor fiber at Y=mS has scale divisors g=1 and g=S, and the [ordering cutoff](https://github.com/eliottcassidy2000/math/blob/e1501f012abd1b258115955d2acef891b35a8944/research/erdos_straus_sharp_universal_short_type_ii_pell_descent_20261214.md) p>mY² holds throughout this window. There can be doubled rows with other scale marks; they are not counted here.

**For p drawn uniformly from the primes in (X,2X], the law of the entire named mark vector differs in total variation by O_(m,A)((log X)^(-A)), for every fixed A>0, from the product law**
```
Pr(+ at q)=Pr(− at q)=1/(q−1),    Pr(0 at q)=1−2/(q−1).
```
In particular the two colored counts, centered at (log log z)/φ(m²) and scaled by its square root, converge jointly to independent standard normals. The probability that there is no row with either marked scale is asymptotic to
```
C_m · (log z)^(-2/φ(m²)),
C_m = lim_(u→∞) (log u)^(2/φ(m²))
                 product_(q≤u, q≡−1 mod m²) (1−2/(q−1)) > 0.
```
For m=4 the exponent is 1/4. This concerns the two specified ordinary branches on prime moduli in a subpolynomial window, not every Type II row and not all primes without exception.

## Compressed CRT for a complete marked distribution

Let a partial mark T specify distinct moduli and a nonzero color on each. Under Haar the event that all marks in T occur has probability 1/φ(d), with d the squarefree product of its moduli. Under the prime law denote the error in this event by e_T. Let J=ceil(B L) with a large fixed B. Every d in the inventory |T|≤J is at most z^J=X^{O_B(1/L)}, hence in the [Bombieri–Vinogradov range](https://wiki.epfl.ch/tan-tnt/documents/TNT%202014-2015/Maynard_Chap_3.pdf). Grouping by d, there are 2^|T| colors per d, and all are reduced CRT classes. Applying Bombieri–Vinogradov at X and 2X and normalizing by the number of primes in (X,2X] therefore controls
```
sum_(|T|≤J) 2^|T| |e_T| ≪_(m,B,A) (log X)^(-A).
```
Indeed the weight per modulus is at most 4^J, a fixed power of log X; choose the log saving in Bombieri–Vinogradov larger. Replacing Li normalization by the actual prime count also costs arbitrarily many logarithms here: the total weighted Haar mass is at most exp(2λ), where λ=∑_q 2/(q−1)=O_m(L), and the modulus-one prime count estimate absorbs that fixed power. This is a many-mark version of the inventory idea from the [first-moment Type II transfer](https://github.com/eliottcassidy2000/math/blob/022ed690114eaa1be2a246de232e57588e05cbdb/research/erdos_straus_type_ii_moving_prime_mean_bombieri_vinogradov_20261214.md); it never invokes the modulus of the entire vector.

For a specified exact configuration S with |S|<J, expand the condition of no extra marks by inclusion–exclusion through extras of size J−|S|−1. The error is at most the sum of probabilities of all size-J extensions of S. This follows from the ordinary Bonferroni bounds on the extra marked events; incompatible colors on the same modulus never occur. Summing over S counts each extension at most 2^J times, because its color is already fixed on each chosen modulus. Configurations with at least J hits have total probability at most the J-th binomial moment. Under Haar that moment is at most λ^J/J!, since the hit indicators on distinct moduli are independent. Under primes it differs by at most ∑_(|T|=J)|e_T|. Taking B sufficiently large makes `2^J λ^J/J!` smaller than any prescribed inverse log power. The errors for smaller partial marks are already controlled by the weighted CRT sum. This proves total variation for the entire vector, not merely its count or any fixed finite collection of coordinates.

## The consequences

Under the product law each colored count has mean ∑ 1/(q−1)=(log log z)/φ(m²)+O_m(1), variance equal to that mean plus O_m(1), and their covariance is −∑1/(q−1)²=O_m(1). The independent row contributions are bounded, so the scalar Lindeberg theorem applied to any fixed linear combination gives the bivariate normal limit. For no hits, the product formula and [Williams's Mertens theorem for arithmetic progressions](https://www.sciencedirect.com/science/article/pii/0022314X74900328) give the constant: the ratio of each factor to (1−1/q)² is 1+O(1/q²). Total variation is negligible even relative to this small probability. This is a statement about the ordinary two-mark family itself; it does not exclude solutions in other rows or settle the Erdős–Straus conjecture.
