# Fifteen visible ternary digits improve the ordinary \(+1\) Collatz readout

> **Later exact result:** [The periodic-potential certificate](collatz_exact_rates_13_15_visible_20261211.md) gives the ordinary rate (192/91) at fifteen visible digits. The finite bands below are preserved as valid bounds and as the route to the exact certificate.

**Proved with a finite exact certificate.** Keep fourteen ternary digits, then reveal one further digit before each inverse strip in the [ordinary \(+1\) Collatz game](collatz_ternary_exact_lookahead_games_20261211.md). Its worst \(n\)-strip cost \(A_{14}(n)\), allowing every positive gap, satisfies
\[
        \left\lceil \frac{253n}{120}\right\rceil
                        \le A_{14}(n)
                        \le \left\lfloor\frac{254n+516}{120}\right\rfloor .
\]
The upper slope \(127/60=2.1166\ldots\) improves the exact \(17/8=2.125\) rate at fourteen visible digits. This is the ordinary fixed-positive-sign controller, not the distinct adaptive-sign result. The new exact **rate** is not yet determined.

## The certificate has a band, not a fake translation identity

Let \(V_n\) be the full value array, \(V_0=0,\ V_{n+1}=F(V_n)\), where \(F\) takes the maximum over the new digit and minimum over every valid positive inverse gap. Prefixes of the exact run are consistent with the previously used reverse doubling cycle. The [standalone C++ replay](../../04-computation/experiments/collatz_15_visible_cycle_scan_20261211.cpp) evaluates \(n\le240\) on all \(3{,}188{,}646\) states. The exact comparison is
\[
        253\ \le\ V_{240}(y)-V_{120}(y)\ \le\ 254
                         \quad\text{for every } y ,
\]
and **both** values occur. In the same run the maximum of \(120A_{14}(n)-254n\) is 516 and the minimum of \(120A_{14}(n)-253n\) is zero. At horizons 120 and 240 the state ranges are respectively \([241,257]\) and \([494,510]\). A separate run using the original least-offer initialization agrees with the maxima and minima at every jointly reported ten-step checkpoint through horizon 170. No phase identification is concluded from agreement of these extrema.

By monotonicity and translation equivariance, applying the same \(F^q\) to each side yields
\[
          V_{120+q}+253 \ \le V_{240+q}\le V_{120+q}+254
                                \quad(q\ge0).
\]
Now reduce any larger horizon by multiples of 120 into the checked range. This propagates both finite intercepts to all horizons even without any exact value-array period. The asymptotic rate, which exists by subadditivity of the worst cost, is therefore in \([253/120,127/60]\). For example \(19/9\) is still possible; the result does not force that experimentally plausible value.

## Why the accelerated initialization remains exact

In the reverse doubling sweep one may replace the search for a globally least offer by a short warm-up. If the old payoff has span \(D=\max V-\min V\), a valid inverse strip always exists within the first four gaps. Indeed of the two smallest gaps of the correct parity, at most one gives a predecessor divisible by three. Thus an optimal positive gap is at most \(D+4\). Start the reverse sweep \(D+4\) positions before its chosen first scored position, with infinite payoff. Those warm-up offers already yield the exact value there; later states are evaluated by the same recurrence as before. This avoids an extra full scan of the expanded unit cycle without putting a search cutoff into the mathematical game.

For a target unit modulo \(3^r\), combine the new worst-case \(r-1\)-strip cost with at most two final moves modulo 3. This yields an erasing suffix with \(r\) odd moves of length at most
\[
             \left\lfloor\frac{254(r-1)+516}{120}\right\rfloor+2 .
\]
The inherited dyadic cylinder/CRT argument makes it literal on positive integers, and the [exact-order mixed tournament compiler](collatz_exact_order_mixed_tournament_readout_20261210.md) can use it after a prescribed prefix. It does not identify the least absolute starting height or prove global Collatz convergence. The next choice is between a longer finite band comparison and a matching pair of sharp potentials for the \(19/9\) candidate; visual periodicity alone is not a substitute for either.

## Sharper continuation: the \(19/9\) upper potential is certified

A subsequent [native replay](../../04-computation/experiments/collatz_15_visible_nineteen_ninths_upper_20261211.cpp) certifies the stronger upper bound
\[
                              A_{14}(n)\le\left\lfloor\frac{19n+39}{9}\right\rfloor
                                     \quad\text{for every }n\ge0.
\]
For \(U=\min_{151\le j\le330}(9V_j-19(j-151))\) pointwise, let \(F_9\) be the same Bellman map with cost \(9e\). Direct verification on all states gives \(F_9(U)\le U+19\). If \(b=\max_y(9V_{151}(y)-U(y))\), then \(9V_n\le U+b+19(n-151)\) for \(n\ge151\); the maximum intercept on this and the earlier finite range is 39. The same replay gives \(951\le V_{566}-V_{115}\le952\) pointwise, giving the certified asymptotic enclosure \([951/451,952/451]\) by propagation of both inequalities. In particular \(952/451<19/9\) (the cross-products are 8568 and 8569), so the plausible exact rate \(19/9\) is **refuted**, even though its additive potential remains convenient for short horizons. This illustrates why an apparent phase trend in the maxima must not be promoted to an exact vector drift.

Consequently the ordinary positive-sign erasing suffix can instead use \(\lfloor(19(r-1)+39)/9\rfloor+2\) steps. The original shorter band remains an independent finite comparison.
