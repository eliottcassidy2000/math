# The ordinary Collatz online digit game has exact rates \(223/104\) and \(192/91\)

**Proved with full-state integer certificates.** For ordinary \(+1\) inverse readout with \(d\) retained ternary digits and one newly revealed digit, the exact asymptotic rates at \(d=12,14\) are respectively
\[
               \ell_{12}=\frac{223}{104},\qquad
               \ell_{14}=\frac{192}{91}.
\]
These complete the exact rate table through fifteen **visible** digits (the other depths are in the [earlier table](collatz_ternary_exact_lookahead_games_20261211.md)). Neither rate is \(2+1/(d-5)\). The all-horizon upper bounds are \(\lfloor(223n+430)/104\rfloor\) and \(\lfloor(192n+395)/91\rfloor\). The result uses only the ordinary \(+1\) branch and all positive gaps. It is not an assertion about the unrestricted full-information limit or global Collatz convergence.

## 1. Use a periodic potential, not necessarily a periodic value iterate

Let \(V_n=F^n0\) for the [full ordinary cycle-sweep Bellman map](collatz_15_visible_ordinary_readout_bounds_20261211.md), and write \(F_q\) for the same map with inverse gap price \(qe\). Thus \(F_q^n0=qV_n\). Use a nominal drift \(p/q\) and normalize by
\[
         T=F_q-p,\qquad
         U=\min_{h\le j\le k}\{qV_j-p(j-h)\}\quad\text{pointwise}.
\]
The nominal drift need not be correct. What matters is a full-array identity \(T^b U=U+c\), giving \(F_q^b U=U+bp+c\). If \(m=\min_y U(y)\) and \(M=\max_y U(y)\), monotonicity and constant equivariance sandwich \(qV_n\) between \(F_q^nU-M\) and \(F_q^nU-m\). Therefore the exact drift from zero is \((bp+c)/(qb)\); it also holds starting from every state. This argument requires neither a stationary potential nor an exact translation equality at any pair of horizons for the special initial array \(V_0=0\).

The [native exact replay](../../04-computation/experiments/collatz_exact_rates_13_15_visible_20261211.cpp) checks the two identities on **every** state:

| retained \(d\) | states | \(p,q\) | envelope \(h,\ldots,k\) | normalized shift \(b,c\) | exact rate |
|---:|---:|:---:|:---:|:---:|:---:|
| 12 | 354,294 | \(15,7\) | \(480,\ldots,600\) | \(104,+1\) | \(223/104\) |
| 14 | 3,188,646 | \(19,9\) | \(151,\ldots,330\) | \(91,-1\) | \(192/91\) |

In particular the old test for an exact \(19/9\) fixed potential at depth fourteen was using the wrong nominal rate. The one-unit change over a period is essential, and it has opposite signs at the two depths. Comparing just the ranges of \(T^bU\) and \(U\) would not certify these conclusions.

## 2. Uniform constants from the same certificate

Let \(B_0=\max_y(qV_h(y)-U(y))\). For \(n=h+kb+j,\ 0\le j<b\), upper comparison gives
\[
             q V_n\le T^jU+pj+k(bp+c)+B_0 .
\]
Combining the finite maxima over \(j\) with direct horizons \(n<h\) yields the two all-horizon intercepts above. This uses a smaller alignment at \(V_h\) instead of only the full span of \(U\).

In particular a prescribed unit modulo \(3^r\) can be reached by a ternary-erasing ordinary suffix of length at most \(\lfloor(192(r-1)+395)/91\rfloor+2\) using fifteen visible digits. The inherited dyadic parity cylinder makes the word literal on suitable positive integer starts. The exact-order tournament compiler may use the word just as before; nothing asserts arbitrary absolute height or ordinary Collatz convergence.

The exact \(d=14\) rate is slightly **below** \(19/9\), while the exact \(d=12\) rate is slightly **above** \(15/7\). This makes both simple nominal-rate guesses false; it is an example where a translated **derived potential** detects a stable period that the raw finite-horizon array comparison did not expose.
