# The ordinary Collatz online digit game has exact rates \(223/104\) and \(192/91\)

> **Continuation:** Section 5 gives the exact rate (90/43) with sixteen visible digits.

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

## 3. The periodic orbit gives stationary certificates

Scale payoffs by \(b\) and use \(S=F_{qb}-(bp+c)\). Then \(S^b(bU)=bU\). The pointwise minimum and maximum of the \(b\) successive phase vectors are a supersolution and a subsolution, respectively, because \(S\) is order preserving and rotates the family. This gives stationary policies at the exact drift, with bounded endpoint error. It does not require averaging the nonlinear map. Moreover \((bp+c)/b\) is in lowest terms for both certificates, so \(b\) is the shortest possible integer additive period at that drift for \(F_q\).

## 4. A first certificate with sixteen visible digits

The [general native band scanner](../../04-computation/experiments/collatz_15_visible_cycle_scan_20261211.cpp), invoked with arguments `15 230 105 115 130`, also reaches \(9{,}565{,}938\) retained states at \(d=15\). It gives
\[
                 240\le V_{230}-V_{115}\le241,\qquad
                 209\le V_{230}-V_{130}\le210
\]
pointwise, hence \(209/100\le\ell_{15}\le241/115<2.1\). These are bands, not a period identity. To get an all-horizon upper bound, the same scan gives \(A_{15}(120)=255\). For \(n=115+115j+t\), \(0\le t<115\), the first band and subadditivity give \(A_{15}(n)\le241j+255+A_{14}(t)\); more lookahead cannot hurt. Inserting the exact-rate upper bound for \(A_{14}\) above yields \(A_{15}(n)\le\lfloor241 n/115+20\rfloor\), which also holds directly for \(n<115\) by the same \(d=14\) bound. The shorter additive bound at \(d=14\) can still be preferable at small horizons.

## 5. Exact rate at sixteen visible digits

The full rate for \(d=15\) is
\[
                                     \ell_{15}=\frac{90}{43}=2.093023\ldots .
\]
Set \(T=F_{10}-21\) and \(U=\min_{141\le j\le240}(10 V_j-21(j-141))\). The [extended native certificate](../../04-computation/experiments/collatz_exact_rates_13_16_visible_20261211.cpp) checks \(T^{133}U=T^{90}U-3\) at every state. In particular the exact translation starts **after** ninety normalized iterates of the envelope; it does not hold as an untested property of \(U\) itself. Taking \(\Phi=T^{90}U\) gives \(F_{10}^{43}\Phi=\Phi+21\cdot43-3=\Phi+900\). Comparison by constant shifts of \(\Phi\) proves the rate from zero, and the stationary min/max phase construction applies as before. This closes the gap in Section 4 rather than inferring a slope from the scalar maxima.

The same run aligns the periodic potential with \(V_{141}\) and checks the earlier horizons. Its all-horizon bound is \(A_{15}(n)\le\lfloor(90n+191)/43\rfloor\), replacing the larger additive constant in Section 4. Thus a unit modulo \(3^r\) can be read out by an ordinary positive-sign suffix of length at most \(\lfloor(90(r-1)+191)/43\rfloor+2\) with sixteen visible ternary digits.
