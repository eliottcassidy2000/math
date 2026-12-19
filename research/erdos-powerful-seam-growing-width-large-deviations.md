# Order-k large deviations for the growing-width powerful seam

Extend [Kaczynski's growing-width Gaussian law](https://github.com/eliottcassidy2000/math/blob/e2abe13819ebb6a24773624e08344b0b8b4c3261/research/erdos-powerful-block-growing-width-typical-gaussian-seam.md). Write L_k=log(Q_k/P_k), where Q_k takes the powerful part after multiplying the k entries and P_k multiplies their individual powerful parts. Use uniform starts on the full CRT period and put U_k=(L_k−E L_k)/k, v_k=k/log k. Then U_k has a large-deviation principle of speed v_k with computable rate
```
I(y) = sup_t (t y − Λ(t)),
Λ(t) = ∫_0^1 [log(1−q(x)+q(x)e^(t d(x))) − t d(x) q(x)] dx
(d(x),q(x)) = (1,{1/x})  for x<1/2
             (2,1/x−1)  for x>1/2.
```
In particular for fixed 0<y<Λ'(+∞), log P(U_k≥y)=−v_k I(y)+o(v_k), and the analogous lower-tail formula holds for Λ'(−∞)<y<0. The upper and lower probabilities at a fixed equal displacement use opposite evaluations of I, not one Gaussian exponent. This is a law for the conversion factor, not an upper bound for either powerful part.

## Cumulant limit

Write L_k=Σ_(p<k) Z_p log p, with independent CRT reads Z_p. For p≤k/2 the support width of Z_p is at most two, since both the multiple-of-p and multiple-of-p² counts vary over two consecutive values. For p>k/2 the same width bound follows because only a double hit contributes. Thus the centered exponential factors are uniformly bounded for fixed real t, along with their first two log-derivatives after scaling by log p/log k.

For p/k in any fixed [ε,1], the chance of a double-prime hit is O_ε(1/k). Ignoring that event changes each centered log moment by O_(ε,t)(1/k). For x=p/k below 1/2 the ordinary multiple count is floor(1/x)+Bernoulli({1/x}); above 1/2 the seam is two times a Bernoulli(1/x−1). Centering deletes the integer base. The factors log p/log k tend to one uniformly in this range. The PNT Riemann sum gives the stated integral from ε to one. Below ε, each log-moment is uniformly bounded and the prime count is O(εk/log k) for fixed ε. Let ε decrease to zero. The proof also gives convergence of the first two derivatives locally uniformly in t by the same bounded-moment estimates.

## Tail probabilities and transfer

The integrand is smooth in t on the real line and strictly convex on a positive measure set, hence so is Λ. For an interior y=Λ'(t), tilt by exp(v_k t U_k), normalized. The new mean tends to y, and its variance is O(1/v_k), since each independent summand of U_k has support width O(log p/k). The exponential upper bound and tilted lower bound on neighborhoods prove the rate formula there. For completeness the full upper bound follows by a finite cover of the uniformly bounded range of U_k, and the lower bound for open sets by taking interior points approaching its infimum (the possible endpoint costs are the one-sided limits). The effective domain is the interval bounded by −∫dq and ∫d(1−q), where the notation means −∫_0^1 d(x)q(x)dx and ∫_0^1 d(x)[1−q(x)]dx. At zero Λ''(0) is the variance integral in the Gaussian result.

The CRT period has log (2+o(1))k. If k≤(1/2−ε)log N, actual starts in [N,2N] have total variation error at most exp(−c_ε k) relative to the CRT law. This is superexponentially small at speed k/log k, hence the same rates transfer (and recentering by the window mean is harmless). No assertion about maximizing starts near a larger width is needed.

## Finite check

The exact per-prime distribution can be computed without enumerating its p² starts: draw c from floor(k/p),ceil(k/p) with the appropriate fractional probability. Given c, the count e divisible by p² is floor(c/p)+Bernoulli({c/p}) because the quotients are a length-c consecutive interval with uniform start modulo p. Return 0 if c<2, otherwise c−e. Summing the exact local exponential factors (floating evaluation) for k=1,000, 10,000, 100,000, 400,000 gives these normalized log moments:
```
k           t=−1      t=+1
1000        .163534   .188885
10000       .166280   .193111
100000      .167909   .195073
400000      .168719   .195952
integral    .177484   .204388
```
The integral figures are numerical illustrations, not part of the proof.
