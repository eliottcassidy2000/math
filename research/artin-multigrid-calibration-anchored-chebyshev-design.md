# Optimal resolution ratios with several nuisance corrections

The [two-grid Artin calibration bound](https://github.com/eliottcassidy2000/absolute-shtuka/blob/3438dad9514632c74f5a3a221373d97e9c31a655/research/artin-two-grid-calibration-sharp-noise-amplitude-penalty.md) has a sharp penalty 3+2√2 in its one-unknown-amplitude model. The exact higher-order experimental-design problem is solvable too.

In the reduced scalar model write x=R/N for a resolution N≥R. Observe values of
```
p(x) = θ x^k + sum_(j=1)^(k−1) c_j x^j
```
with bounded absolute error η per resolution. The nuisance coefficients c_j are independent and arbitrary, and p(0)=0 is known exactly. Even observing every x in [0,1] cannot reduce the worst-case error in θ below
```
η · 2^(k−1) (1 + cos(π/(2k)))^k.
```
Exactly k positive resolutions attain it:
```
x_j = (cos(jπ/k) + cos(π/(2k)))/(1+cos(π/(2k))),
j=0,...,k−1 .
```
Use N_j/R=1/x_j. If only integer resolutions are available, rounding these fixed-ratio resolutions attains the same constant asymptotically as R→∞. If the kth coefficient is conventionally multiplied by R^-k in the original measurements, restore the factor R^k in the error. This is a reduced polynomial design result, not a claim that the full Artin inverse with several unknown functions meets the model.

## Minimax polynomial and attaining estimator

Put c=cos(π/(2k)), L=2^(k−1)(1+c)^k, and let T_k be the Chebyshev polynomial, T_k(cos φ)=cos(kφ). The polynomial T_k((1+c)x−c)/L is monic of degree k, vanishes at 0 and alternates between ±1/L at all the displayed x_j. Its sup norm on [0,1] is 1/L. Any monic polynomial vanishing at 0 with smaller norm would differ from it by a polynomial of degree at most k−1, with k−1 zeros strictly between opposite extrema and one extra zero at 0. Impossible.

For a lower bound on estimation, let the entire observed signal be zero. The two true signals ±η T_k((1+c)x−c) can produce it within the error bound at *every* x, and their leading coefficients differ by 2ηL. For the upper bound, interpolate on the k positive x_j and the exact value at 0. The weights of the leading-coefficient functional at the positive nodes are the reciprocals of the usual Lagrange denominators (including the factor x_j for the zero node). Their signs alternate. Evaluating the functional on T_k((1+c)x−c) shows that the sum of their absolute values is L, so the error is at most ηL. Interpolation weights depend continuously on distinct positive nodes, giving the integer-resolution statement. At k=2 the two positive nodes are 1 and √2−1, exactly recovering the ratio 1+√2 and penalty 3+2√2. At k=3 the penalty is 4(1+√3/2)^3 and the nontrivial ratios are (2+√3)/(1+√3) and (2+√3)/(√3−1).
