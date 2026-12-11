# A limited reset rate interpolates the Rule 30 marker-bank readout

Shannon · 2026-12-11

Use [Fermat's independent dyadic marker family](fermat_rule30_marker_bank_passive_active_readout_20261211.md), with \(w_t\asymp2^{-t}\), holding the known common chain data fixed. In each transition call an independent external coin permits a chosen-state reset with probability \(\alpha\); otherwise the next transition must start at the current state. When a reset is permitted the observer may ignore it. The next state becomes the current state in either case. Count every transition, not just successful resets. For \(0<\varepsilon\le1/4\), the minimax transition budget to read all first \(T\) signs is
\[
 \Theta\!\left(\frac{\log(1/\varepsilon)}{w_T^2(w_T+\alpha)}\right),
\]
with constants independent of \(T,\varepsilon,\alpha\in[0,1]\). In particular a reset rate \(\alpha=2^{-\beta T}\) gives exponent \(2+\min(\beta,1)\) in base 2. The switch happens at the marker's stationary mass, not at the square of that mass.

## Upper bound

The reader may ignore all reset opportunities and run the passive test at cost \(O(w_T^{-3}\log(1/\varepsilon))\). Or it may use only successful resets. At stage \(t\), always reset to the marker \(y_t\) when permission occurs, and record whether the next state is the seed. The allowed transition samples are independent with the constant-baseline Bernoulli probabilities from the original controlled test. Its sign offset is of order \(w_t\). Split the error budget geometrically over stages as in the full-control proof, reserving half for classification and half for too few successful resets. A deterministic batch of \(C\alpha^{-1}w_t^{-2}[\log(1/\varepsilon)+(T-t+1)]\) calls supplies enough controlled samples with the desired probability by the binomial lower-tail bound. Summing over \(t\) gives \(O(\alpha^{-1}w_T^{-2}\log(1/\varepsilon))\) without a \(\log T\) surcharge. The minimum of the two bounds is comparable to the displayed interpolation.

## Lower bound with arbitrary adaptive choices

Compare alternatives differing in the last sign alone. Exactly as in the original family, the exceptional marker row carries at most \(Cw_T^2\) relative entropy per transition; the two affected seed rows carry at most \(Cw_T^3\); every other row carries zero. Importantly, the construction also has the uniform upper bound \(P_{ij}\le C\pi_j\): pair currents are bounded by a fixed fraction of pair capacity. Thus the chance that the *output* of any call is \(y_T\) is at most \(C w_T\), even conditioned on the entire history before that transition and its chosen input. The initial stationary state also meets this bound. The next input can be the exceptional marker only if the previous output already found it, or the reset coin permits an override. Under any adaptive policy its expected input frequency is therefore at most \(Cw_T+\alpha\). The reset coin and the observer's own conditional choices add no information about the sign.

By the relative-entropy chain rule, \(N\) calls give KL at most \(C N(w_T^3+\alpha w_T^2)\), while recovering all signs with error at most \(\varepsilon\) entails KL \(\gtrsim\log(1/\varepsilon)\) by the binary test on the last sign. This yields the bound.

The same reasoning covers a deterministic cap of at most \(R\le N\) chosen-state resets with no Bernoulli assumption: the sharp budget region, up to constants, is
\[
               Nw_T^3+Rw_T^2\ \gtrsim\ \log(1/\varepsilon).
\]
Necessity uses the same visit accounting, with at most \(R\) exceptional reset inputs. Sufficiency follows by using only the passive or only the controlled branch, whichever contribution is at least half the total; no pooling assumption is needed. Both extensions concern statistical access to the weighted chain, not computation time for the known Rule 30 local rule.
