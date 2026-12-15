# Feedback norm fibers: typical, average, and maximum are different scales

Use [Shannon's exact reciprocal-factor test and fiber count](https://github.com/eliottcassidy2000/math/blob/92d366b0ea7e524a0bfcf00e56fa9e6adc69194b/research/gilbreath-finite-feedback-norm-count-and-fibers.md). For an attainable monic constant-one target Q of degree n, let F(Q) count its shortest feedback laws. The result is about the finite-feedback norm model, not a claim about the actual prime carries.

For a uniformly chosen attainable degree-n target, write L=log F(Q), with natural logs. Then

    (L−(log 2)/2·log n) / ((log 2) sqrt((log n)/2))

converges to a standard normal distribution. The **average** size of F(Q) is asymptotic to sqrt(πn)/(2K), with K the inert Euler-product constant in Shannon's count. The largest size has log₂ F_max(n) asymptotic to n/log₂ n. Thus the typical exponent, the mean exponent, and the extremal scale are all different.

## Moment series and Gaussian fluctuations

For complex s near either 0 or 1, put α(s)=2^(s−1). The exact weighted generating series is

    Σ_n X^n Σ_(Q attained, deg Q=n) F(Q)^s
      = (1−2X)^(-α(s)) A_s(X),
    A_s(X) = (1−X)^(2^s)
       · ∏_(f inert) (1−X^(2 deg f))^(α(s)−1)
       · ∏_(f split) [ (1−X^deg f)^(2^s) Σ_(m≥0) (m+1)^s X^(m deg f) ].

Indeed inert multiplicities must be even and add no choice; split multiplicity m contributes m+1. The split-only Euler factor to first order in X^deg f is 2^s. As Shannon's ZL computation shows, the split-only product of (1−X^deg f)^(-1) is (1−X)(1−2X)^(-1/2) times the inert product of (1−X^(2 deg f))^(1/2). Taking out its 2^s power gives the formula. All the remaining local factors equal 1+O(|X|^(2 deg f)) uniformly for s in a compact neighborhood, so A_s is analytic on a fixed disk of radius bigger than 1/2. It is positive at X=1/2 for real s.

Convolving its exponentially decaying rescaled coefficients with the binomial coefficients of (1−2X)^(-α(s)) gives, uniformly for s near zero,

    Σ_(Q attained) F(Q)^s
        = [A_s(1/2)/Γ(α(s))] 2^n n^(α(s)−1) (1+O(1/n)).

The same proof works near s=1. To see the uniform coefficient step directly, split the convolution at n/2. On the first part use the uniform gamma-ratio asymptotic and replace (n−j)^(α−1) by n^(α−1)(1+O(j/n)); the second part is exponentially small. Near the centers s=0 and 1 the analytic leading coefficient does not vanish. Dividing by the s=0 count gives a moment-generating function with n dependent factor exp((α(s)−1/2)log n). Expanding α(s) at zero to second order with s of order 1/sqrt(log n) proves the normal limit (for instance by convergence of characteristic functions). It also gives the stated mean and variance of logarithmic size up to O(1) by analytic differentiation. Under uniform shortest laws instead of uniform targets, the target distribution is size-biased by F; expansion near s=1 gives mean log F=(log 2)log n+O(1) and variance (log 2)^2 log n+O(1).

At s=1 the split local correction equals one, as Σ(m+1)x^m=(1−x)^(-2), and the inert correction equals one too. Therefore the total number of shortest laws is **exactly 2^(n−2) for n≥2** by extracting (1−X)^2/(1−2X). Division by Shannon's asymptotic count yields the claimed mean fiber. A typical target has fiber n^((log 2)/2+o(1)), with smaller exponent than the mean fiber's 1/2.

## Extremal fibers

Let D=floor(log₂ n−4 log₂ log₂ n). The split factors of degree ≤D are at most O(2^D) distinct factors, even without using splitting. Each contributes log₂(m+1)≤log₂(n+1) to log₂ F, so these contributions sum to o(n/log₂ n). For larger factors use log₂(m+1)≤m and total weighted degree ≤n, giving at most n/(D+1). This gives the upper bound.

For the lower bound take d=ceil(log₂ n)+2. The number of split irreducibles of degree d is (2^(d−1)+O(d·2^(d/2)))/d: in F_(2^d) exactly half the elements have absolute trace zero, and applying inversion to nonzero elements preserves that count up to one. Remove proper subfields (their combined size is O(d·2^(d/2))), then divide by the orbit size d. Thus there are enough distinct split factors of degree d to choose floor((n−3)/d) of them. The residual degree is at least three and is filled with degrees two and three: (u+1)^2 is an attainable degree-two factor and u³+u²+1 is an irreducible split degree-three factor. Every chosen distinct split factor contributes one bit, giving (1−o(1)) n/log₂ n. This large extremal fiber is therefore not approximated by either the typical logarithmic law or the mean.

This counts laws in the stated finite norm model. It says nothing about arithmetically observed carry-word frequency or automatic attainability of a desired target from the prime tape.
