# Cayley tuning of the conductor-average window

The preceding Laguerre large-sieve proof holds at every fixed scale a>1/2, with
\[
P_a=\frac{2a+1}{2a-1},\qquad
\sum_{q\le Q}\frac q{\varphi(q)}\sum_\chi^*|d_{\chi,k}^{(a)}|^2
\ll_a Q^2+(k+1)^2 P_a^{2k}.
\]
Here the scalar packet is the coefficient of 1/L(1/2+a(1+w)/(1-w),chi). Accordingly the simultaneous window for most characters extends to k<=log_{P_a} Q-log_{P_a}log Q with the same polylogarithmic ceiling and exceptional fraction as before.

Only two changes are needed in the proof. The log sample points become x_n=2a log n and the coefficient stays n^-1/2 f_k(x_n), so the sampling Sobolev bound is uniform in k with an a-dependent constant. The tail Cauchy norm on a dyadic interval N is at most r^-k N^(1-sigma_r), with sigma_r=1/2+a(1-r)/(1+r). Now choose r=(1/P_a) k/(k+1), just below the threshold sigma_r=1, and the sum over dyadic blocks gives O_a((k+1)P_a^k).

Euler's resolution budget has an exact counterpart here. As a grows, log P_a~1/a, whereas an off-line zero at distance delta from the critical line gives a coefficient signal with log(1/|w_rho|)~2delta/a. Thus the number of tested coefficients in the unconditional conductor-average window grows linearly in a, but its scale-normalized spectral budget (k times the single-zero growth exponent) asymptotically stays 2delta log Q. Increasing a does not convert this finite averaged result into an all-order bound.
