# Unanimity adds independent exponential log-distance

In the radius-first reciprocal location ensemble with density proportional to Δ(u)²∏|u_i|^α on [−1,1]^s, α>−1, write R=−Σ log|u_i| and U for the event that all signs agree. The [moving-wall unanimity rate](https://github.com/eliottcassidy2000/math/blob/4fbc3e89da79ea178a1ed302fe6b6d2656d1f7d6/research/euler-staircase-moving-wall-unanimity-rate.md) describes the probability of U. There is also an exact finite law for what U does to R:

    R | U  ≡_law  R + D,
    D = Σ_(i odd, j even; 1≤i,j≤s) Gamma(shape=2, rate=α+i+j−1),

where all the displayed summands are independent, and D on the right is independent of an *unconditioned* draw of R. Thus the absolute product conditioned on unanimity is the unconditioned product multiplied by an independent product of two Beta(α+i+j−1,1) variables for each cross-parity index pair. This couples a scalar statistic, not configurations site by site.

## Two proofs

Tilting α by z softens each weight by exp(−zR) for z≥0. Thus the ratio of the conditional and unconditional Laplace transforms of R is p_s(α+z)/p_s(α). The cited Cauchy product reduces this ratio to ∏[(α+i+j−1)/(α+z+i+j−1)]² over odd-even pairs. This is the Laplace transform of D, and uniqueness of Laplace transforms gives the result.

For an independent check that also resolves both marginals: expand the two Vandermonde determinants under the integral. Integration gives s! times their moment determinant. On [−1,1] the moments vanish at odd powers, giving one Cauchy block on each index parity; on [0,1] every entry is 1/(α+i+j−1), giving a single Cauchy determinant. Ratios under the tilt cancel each determinant's numerator. Thus unconditioned R is itself the sum of independent exponentials with rates α+i+j−1 over all ordered **same-parity** pairs; conditioned R uses **all** ordered pairs. The negative-sign chamber has the same distribution as the positive-sign chamber. Replayed 132 exact fraction-free determinant comparisons for 2≤s≤12, α in {0,1,3,11}, and z in {1,2,7}; all matched the cross-parity factorization.

## Fluctuations of the independent increment

With r_ij=α+i+j−1, the mean and variance of D are 2Σr_ij^−1 and 2Σr_ij^−2. For fixed α, the variance is (1/2)log s+O_α(1), since rate α+2k occurs k times for k≤floor(s/2), and the remaining triangular tail is bounded. For α/s→c>0, the variance tends to

    (1/2) log((c+1)²/[c(c+2)]),

while the mean divided by s tends to ∫∫ (c+x+y)^−1 dx dy /2. These are ordinary Riemann sums of mesh density 1/4. In a strong wall α≫s, the variance is asymptotic to s²/(2α²).

The centered, variance-normalized D is asymptotically standard normal for **every** sequence α_s>−1 as s→∞. Indeed the ratio of the sum of centered absolute third moments to the variance to the power 3/2 is bounded by a universal constant times (α+2)^−1/(Σr_ij^−2)^1/2. For α≤√s, the sum of inverse squared rates is at least a constant times log s, by using k between √s+1 and floor(s/2). For α>√s, at least a constant times min(α,s)² pairs have r_ij≤3(α+2), by restricting to the bottom-left square. Both estimates send the ratio to zero. The fluctuation statement is about the added independent log-distance, not the count of positive signs.

## A finite prefactor for comparing proportional walls

For fixed c,d>0 set I(c)=∫_[0,1]² log(c+x+y) dx dy and B(c)=log[c(c+2)/(c+1)²]. The rate refines to the following comparison, uniform for c,d in compact positive intervals:

    log[p_s(cs)/p_s(ds)]
      = −(s²/2)[I(c)−I(d)] + [B(c)−B(d)]/6
        + 1_(s odd) (1/2)log[(c+1)/(d+1)] + O(s^−2).

Indeed, in the denominator product the rescaled pair sums equal the sums of two midpoint meshes with common step 2/s. For even s the midpoint rectangle is [0,1]². The first two midpoint boundary corrections sum to −B(c)/12 in the unmultiplied log-denominator sum. For odd s the rectangle has sides 1+1/s and 1−1/s. The integral correction is −s^−2 log(c+1)+O(s^−4) (second derivative of the moving rectangle), which contributes −log(c+1)/4 to that sum. The boundary correction changes by only O(s^−2) by symmetry, and the next midpoint remainder has the same order. Multiply by −2 and take the ratio. This tracks an even/odd factor hidden by the quadratic rate without needing a numerator asymptotic. Numerical checks up to s=641 agreed with the correction.

All statements take the reciprocal-location radius limit first. None supplies a prime-adjacency bound.
