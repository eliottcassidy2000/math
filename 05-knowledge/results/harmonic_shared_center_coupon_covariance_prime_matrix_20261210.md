# Shared-center coupon marks read the full prime covariance matrix

December 10, 2026. [Euler's two-board comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1796892584488509) detects whether the short-interval variance tends to zero. Keeping the exact coupon intensity and sending it slowly to zero gives a quantitative matrix version, including signed residue combinations. The small bias can be controlled without assuming short-interval prime asymptotics.

Fix a modulus q, an exponent 0<θ<1, H=X^θ, and choose x uniformly in [X,2X]. Let
    D_a(x)=φ(q) log X · #{x<p≤x+H : p≡a mod q}/H
for reduced classes a. The usual fixed-modulus Brun–Titchmarsh upper bound makes all D_a bounded uniformly at this fixed θ (see e.g. [Montgomery–Vaughan, The large sieve](https://doi.org/10.1112/S0025579300005313) for sieve bounds; the elementary alternative below does not need this bound). At the same x and for each desired class, draw independent coefficient boards, with one marked coupon p² for each prime in that class and interval. Take B_x=floor(3x²/2), so the only coefficient ≤B_x having valuation two at each such prime is p². The event I_a is that all its coupons appear. This is a square-coupon mark even for classes not eligible for cubic Haar; no Haar label is needed in the covariance experiment.

Let t=t(X) with X^(−A)≤t≤1 for some fixed A. Tune n=n(x,X) uniform draws from [1,B_x] so the single coupon-miss probability a_x=(1−1/B_x)^n gives
    −log(1−a_x) = t φ(q)log X/H · (1+O(1/B_x)).
The tuning exists by rounding n to an integer; changing n by one changes a_x by a relative O(1/B_x). If I_a and I_b' are sampled on independent boards conditional on x, then
    Cov(I_a,I_b')/t²
      = Cov(D_a,D_b)
        + O(t sqrt(Var D_a Var D_b))
        + O((1+t log X)/X²).
In particular t=X^(−A) gives a polynomially accurate covariance readout. Any fixed signed residue combination, including a Dirichlet mode when restricted to reduced classes, can be evaluated from this matrix. This is an observation identity, not a prime-variance bound or an efficient Monte Carlo estimate of such small covariances.

## The finite correction is smaller than the scale of the mark

Let K be the number of coupons in a given observed class. Different primes give distinct coupons, and one draw can hit only one. By inclusion–exclusion
    S_a(x):=Pr(I_a=1 | x)
      = Σ_(j=0)^K (−1)^j binom(K,j)(1−j/B_x)^n.
Compare this with (1−a_x)^K. The j=0,1 terms agree exactly. For every j≥2 in this range, the absolute difference between (1−j/B_x)^n and a_x^j is at most C n j(j−1)a_x^j/B_x²: expand log(1−j/B_x)−j log(1−1/B_x), and use that the difference is nonpositive. Here K≤H+1=o(B_x). Summing the absolute errors gives
    |S_a(x)−(1−a_x)^K| ≪ (n/B_x²)(K a_x)^2 exp(K a_x).
Since n=O(B_x log X) and K a_x=O(t), that is O(t² log X/X²). The integer tuning causes error O(t/X²). Thus S_a(x)=e^(−t D_a(x))+O(t/X²+t²log X/X²), uniformly in the center. This keeps the factorial correction, rather than throwing it into an O(a_x) Poisson approximation.

## Covariance at shared centers

Conditional independence gives Cov(I_a,I_b')=Cov(S_a,S_b), including for two copies of the same class. The uniform error above changes the covariance by O(t·error+error²), since the modeled survival variables have range O(t). For a second independent center x', the product of differences identity for covariance and the mean value theorem give
    (e^(−tD_a(x))−e^(−tD_a(x')))/t
      = −(D_a(x)−D_a(x')) · (1+O(t)).
The factors for a,b multiply, and Cauchy–Schwarz on the resulting difference product gives the displayed matrix estimate.

Even without Brun–Titchmarsh, K≤H+1 gives D_a=O_q(log X) for any H≥1 with H=o(X). Taking t≤1/log X restores bounded K a_x. The same proof then has relative covariance error O(t log X sqrt(Var D_a Var D_b)) and additive error O((log X)^2(1+t(log X)^2)/X²). Thus the comparison works well below the range of known short-interval asymptotics; what remains difficult there is bounding the covariance matrix itself.
