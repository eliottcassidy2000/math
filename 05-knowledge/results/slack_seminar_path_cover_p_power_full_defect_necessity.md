# Full Sylow divisibility forces a maximal odd cycle at orders p^a

Dec 10, 2026. [Euler's invariant-tournament construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796946851750429) realizes the full fixed divisor \(p^{v_p(n!)}\) prime by prime. The following gives a converse geometric constraint at the p-power orders, independent of automorphism groups.

**Theorem.** Let p be odd and \(n=p^a\), \(a\ge1\). If \(p^{v_p(n!)}\) divides every path-cover count \(P_k(T)\), then the odd-cycle defect degree is maximal: \(P_k(T)=kF(k^2)\) with \(\deg F=(n-1)/2\) and \(F(0)\ne0\). Consequently the tournament has a directed Hamilton cycle, and is strong. More generally among odd n≥3, the p-powers are exactly the orders at which **formal odd monic integer polynomials** of degree n with full \(p^{v_p(n!)}\) fixed divisor must have a nonzero linear coefficient.

## Central-factorial coordinates expose the linear coefficient

Put \(E_j(x)=x\prod_{i=1}^j(x^2-i^2)\). Every odd monic degree \(n=2r+1\) polynomial has a unique expansion \(\sum_{j=0}^r c_jE_j\) with integral coefficients, \(c_r=1\). Since
\[
 E_j(k)=(2j+1)!\binom{k+j}{2j+1},
\]
evaluations at \(k=1,\ldots,r+1\) are lower unit triangular after extracting the listed factorials. Thus the full \(p^V\) fixed-divisor condition \(V=v_p((2r+1)!)\) is exactly \(v_p(c_j)\ge V-v_p((2j+1)!)\) for each j. The linear coefficient of \(E_j\) is \((-1)^j(j!)^2\). Any lower j contribution to the linear coefficient of the full polynomial therefore has valuation at least \(V-d(j)\), where
\[
 d(j)=v_p\!\left((2j+1)\binom{2j}{j}\right).
\]

For \(2j+1<p^a\), put \(t=v_p(2j+1)\). The first t digits of j in base p are all \((p-1)/2\), so they create no doubling carries. There can be no carry out of the top digit since \(2j<p^a\). The remaining a−t columns create at most a−t−1 carries. By the factorial formula for the binomial valuation, \(d(j)\le a-1\). At \(r=(p^a-1)/2\), all a digits equal \((p-1)/2\); there are no carries and \(d(r)=a\). The monic top term therefore has linear coefficient of valuation exactly \(V-a\), while every lower contribution is at least \(V-a+1\). No cancellation is possible.

For a tournament the coefficient of k counts weighted odd-cycle packings with exactly one component after contraction. Since the order is odd, such a packing can only be a directed Hamilton cycle (except the vacuous one-vertex case). The coefficient is positive, giving the asserted strongness.

## Why this is the sharp formal distinction among odd orders

At an odd n that is not a p-power, choose \(a=\lfloor\log_p n\rfloor\) and \(j=(p^a-1)/2<r\) (if \(n<p\), use \(j=0\)). The same digit argument with the current number of digits gives \(d(r)\le a=d(j)\). Then
\[
 E_r-\frac{E_r'(0)}{E_j'(0)}E_j
\]
is monic, odd, integral (the ratio is a signed square of a factorial quotient), and has zero linear coefficient. Its lower coefficient has enough p divisibility for the full fixed divisor because \(d(j)\ge d(r)\). This gives the converse in the formal polynomial class. It does not assert that off the p-power orders those formal cancellations have a tournament realization.
