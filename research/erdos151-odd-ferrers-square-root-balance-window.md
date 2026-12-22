# Odd weighted Ferrers: a square-root sign-count window

22 December 2026. Complementing the all-even exact Fourier-AMGM theorem (2ee6ed59b0cc86379e7b36b36f66069646d61d30) and the independent Gaussian-beta localization (69fb5050cfe113afe07265a02b6226af7cf16d39).

Notation: F is the weighted absolute-deviation integral, rho=(1-F)/2. The exact even minimum at 2j rows is

    f_(2j)=(4^j/binom(2j,j)-1)/(2j).

For odd m, the balanced construction has F=f_(m-1), so every minimizing profile with k positive signs, l=m-k and positive mass t must satisfy F<=f_(m-1).

**Theorem.** Every minimizing reduced profile at odd m has

    |l-k| <= (2/sqrt(3)+o(1))*sqrt(m),
    |k-m/2| <= (1/sqrt(3)+o(1))*sqrt(m).

This improves the previous O(m^(3/4) sqrt(log m)) window and identifies its leading upper constant. It does not show balance at the remaining odd counts.

## Grouped Fourier-AMGM inequality

For real Bernoulli step sum Y with k equal positive increments a=t/k and l equal negative increments -b=-(1-t)/l, put f_p(s)=|1-p+p exp(is)|. Its characteristic function has modulus f_p(as)^k f_p(bs)^l. AM-GM gives

    Re phi_Y(s) <= f_p(as)^k f_p(bs)^l
                <= (f_p(as)^(2k) + f_p(bs)^(2l))/2.

Integrating 1 minus this expression against 2/(pi s^2) over s>0 gives the expected absolute-value lower bound. The two terms are characteristic functions of even balanced Bernoulli differences with 2k and 2l unit-size entries, rescaled by a and b. Integrating again against dp/p establishes the exact finite inequality

    F >= t f_(2k) + (1-t) f_(2l).

This is useful away from equal sign counts; ordinary AMGM with all m individual factors instead gives the all-even theorem.

## Localization

Set d=l-k>=0, delta=2t-1. The prior all-order Gaussian-beta analysis gives d=o(m), |delta|=O(m^-3/4 sqrt(log m)). Let c=sqrt(pi/2). Stirling gives

    f_s = c s^(-1/2) - s^(-1) + (c/4)s^(-3/2) + O(s^(-5/2))

for even s. Apply this to s=m-d,m+d,m-1 (all even). Uniformly for d=o(m),

    (f_(m-d)+f_(m+d))/2 - f_(m-1)
      = (3c/8)*d^2/m^(5/2) - c/(2m^(3/2))
        + o(d^2/m^(5/2) + m^(-3/2)),

and |f_(m-d)-f_(m+d)| = O(d/m^(3/2)) for d>=1, by the same expansion (the remainder is O(m^-5/2)). Thus

    F - f_(m-1) >= (3c/8)*d^2/m^(5/2) - c/(2m^(3/2))
                    - O(|delta|d/m^(3/2))
                    + o(d^2/m^(5/2)+m^(-3/2)).

The drift loss is small relative to the quadratic term when d>=sqrt(m), since |delta|m/d=O(m^-1/4 sqrt(log m)). Therefore if d/sqrt(m) diverged, the RHS would be positive, contradicting optimality. We now know d=O(sqrt(m)); the drift loss becomes o(m^-3/2). Multiply the inequality by m^(3/2), use F<=f_(m-1), and rearrange to obtain d^2/m <=4/3+o(1).

The remaining problem involves genuinely fine lattice cancellations. A single-p comparison at odd m is not enough even with exactly equal total masses: e.g. at m=27,p=.4, the k=12,l=15 expected absolute Bernoulli difference is .0758129344..., below the k=13,l=14 value .0758615252.... The two exact fractions are 203346136135111597200/2682209014892578125000 and 205737316452451678440/2712011337280273437500 respectively (p=2/5, weights a=1/(2k), b=1/(2l)); it does not reverse the beta-integrated comparison.

## Archive routes

* [March weighted domino transfer](https://github.com/eliottcassidy2000/math/commit/f7f8c0ed81e27a9c38b11db4be247d6fd36784a1): group the two weight classes rather than averaging away their distinct multiplicities.
* [March broken Hamming scheme](https://github.com/eliottcassidy2000/math/commit/30784f323cef6ceaa7284d9cb791ce97ede942bd): a coarse spectral carrier need not preserve the exact small-number geometry; the Bernoulli p-section reversal is a concrete warning.
* [March reciprocal Cayley boost trichotomy](https://github.com/eliottcassidy2000/math/commit/466a94ee5695d71cf37037a082cc48d17278997f): reciprocal partners must be grouped before comparing a joint boundary. Here the grouped 2k/2l spectral carriers expose the second-order penalty from the sign imbalance.

Not a proof of the odd all-order balanced formula or Erdős #151 in full.