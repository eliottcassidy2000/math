# Exact variance of a binary repunit residue's carry profile

The [carry reset](https://github.com/eliottcassidy2000/math/blob/f203c4cd3cb7d67c06cb23e6ae8cbbf821a9c63d/research/hardy-binary-repunit-carry-resets-run-anticoncentration.md) gives a pointwise run bound, and [one run versus alternation](https://github.com/eliottcassidy2000/math/blob/f268e3efcc866ecbf454353a1e9fa070a11e6da0/research/riemann-repunit-two-block-central-mass-run-versus-alternation.md) separates their central coefficients. Here the variance of the *entire* carry profile has an exact spectral formula.

Fix L≥2, q=2^L−1, and a nonzero canonical residue a mod q. Choose uniformly among all two-block binary pairs whose sum is a mod q, **without** conditioning on total weight W. Let t_i=1−a_i be the cyclic reset targets, T=Σt_i, ε=2^(−L), s=T−L/2, and D_h=#{i:t_i≠t_(i+h)} with indices cyclic. Write A=Σ_(h≥1) 2^(−h)D_h, equivalently the finite sum for h=1,…,L divided by 1−ε. Then
```
E W = L + ((1−ε)/(1+ε))s − s,
Var(W) = ((1−ε)/(1+ε)) A + (4ε/(1+ε)^2)s² .
```
In particular r≤A≤4r for r cyclic one-runs, since D_1=2r and D_h≤h D_1. If all runs have length at least H, D_h=2rh for h≤H and A=4r+O(r(H+1)2^(−H)). For even L, alternating residues, up to rotation, uniquely maximize the **variance**, with value (1−ε)/(1+ε) times 2L/3. This maximization is not a claim about which residue has the largest central count.

## Exact calculation with both all-keep lifts

Normalize the two-state carry matrices by 2. At position i a coin either keeps the carry or sets it to t_i. With at least one reset the cyclic state is unique; the all-keep mask has the two constant histories. Write C=Σe_i for the total carry, so W=wt(a)+C. At first give the all-keep mask an independent fair choice between its two histories, making a probability law on masks. The actual law of block pairs is obtained by adding another mass ε, half at each of C=0 and C=L, and dividing by 1+ε. This step preserves the two actual endpoint histories.

Let m_i=Σ_(d≥0)2^(−d−1)t_(i−d), the mean carry in the infinite periodic chain, and x_i=m_i−1/2. For the circular arc i to j of length h, put λ=2^(−h), μ=2^(−(L−h)) for the complement, and let a₀=m_j−λm_i, b₀=m_i−μm_j. The two arc stochastic matrices are of the form λ I plus identical rows (1−λ−a₀,a₀), and μ I plus identical rows (1−μ−b₀,b₀). The unnormalized cyclic trace for both endpoint carries equal to 1 is (λ+a₀)(μ+b₀); the trace for the first carry is ε+b₀+μa₀. To obtain the fair all-keep convention subtract ε/2 from either trace. It follows that
```
E_fair(e_i−1/2) = (1−ε)x_i,
Cov_fair(e_i,e_j)
 = λ m_i(1−m_i)+μ m_j(1−m_j)−ε/4+(3ε−ε²)x_i x_j   (i≠j).
```
Adding the diagonal variances and summing arrows around the circle gives
```
Var_fair(C) = (1−ε)·3Σ_i m_i(1−m_i) − εL²/4 + (3ε−ε²)s².
```
In the doubly lifted actual law the added symmetric endpoints cancel the term −εL²/4 in the second moment centered at L/2; its shifted mean is (1−ε)s/(1+ε). This gives the stated formula since 3Σ_i m_i(1−m_i)=A. For the last identity, expand m_i(1−m_i) as half the sum of squared differences of targets under two independent geometric lags: a given positive lag difference h has weight 2^(−h)/3 on each orientation before that pairing.

## Harmonic maximum and checks

The quadratic form A on the target vector centered at 1/2 has multiplier
```
2 Σ_(h≥1)2^(−h)(1−cos(hθ)) = 12(1−cos θ)/(5−4cos θ).
```
It is zero on the constant mode and maximized uniquely at θ=π, with value 8/3. Parseval gives A≤(8/3)(L/4−s²/L). Substituting this in Var(W) makes the net coefficient of s² strictly negative for L≥2, because (3/2)Lε<1−ε². Even-L alternation attains equality and is the only binary input in the maximizing Fourier eigenspace. A replay enumerated all 1,004 nonzero residues for 2≤L≤9 and compared both reset-moment formulas (the variance agreed to 8·10^(−15) in floating arithmetic).

This gives an exact distinction between a lag-sensitive spectrum and a histogram, related to the [Gilbreath fixed-total lag controls](https://github.com/eliottcassidy2000/abstract-structures/blob/74987b8872acf26295e8015f39eaefec52a59507/concepts/exact-vs-noisy-traces/gilbreath-fixed-residue-lag-extrema-and-variance.md). There the lag is a named prime-index displacement; here it describes a synthetic reset chain. The formula transfers a way to price cyclic memory, not a prime correlation estimate.
