# Consecutive reflection has a quantitative obstruction; free powers do not

This extends the [consecutive-power and polygonal parity packet](../consecutive_powers_polygonal_parity_20261209/README.md) and the [summand/multiplicand and Pell lanes](../summand_multiplicand_square_gaps_parity_carry_20261209.md). There is already a complete no-solution theorem for strictly adjacent positive integer rows at powers k≥3, due to [Felten and Müller-Stach, Theorem 1](https://arxiv.org/abs/1312.5943). The result below instead locates the *unique real* balance uniformly in both parameters and gives an elementary alternative in the prime-exponent case. Nothing here assumes that a one-variable degree-k equation imposes k independent constraints.

## 1. A uniform bracket and a factor test

Consider n+1 terms \(m-nd,\ldots,m\) against n terms \(m+d,\ldots,m+nd\), where d>0 and the terms are positive. Write \(x=m/d\), \(N=n(n+1)\), \(S_r=\sum_{i=1}^n i^r\). The reflection keeps only odd binomial terms:
\[
 x=kN+\sum_{\substack{3\le r\le k\\r\text{ odd}}}\frac{2\binom kr S_r}{x^{r-1}}.
\]
For k≥3 the right side strictly decreases, so a unique positive root exists and is larger than kN. For k=1,2 the pivots are N and 2N. With integer m,d the polynomial is monic and the normalized root must be integral; multiplying the stride cannot fix a fractional pivot.

For k≥3 put \(c_k=(k-1)(k-2)/(12k)\). Uniformly in n and k,
\[
 \frac{c_k}{(1+c_k/(kN))^2}<x-kN<c_k,\qquad
 0<c_k-(x-kN)<\frac{2c_k^2}{kN}.
\]
The leading \(r=3\) term is \(c_k(kN/x)^2\). For \(x\ge kN\), each subsequent odd term divided by the preceding one is at most \(\rho=1/(20(n+1)^2)\): use \(S_{r+2}\le n^2 S_r\), the binomial ratio, and \(r\ge3\). At the candidate \(x=kN+c_k\), the whole sum is at most \(c_k/[(1+c_k/(kN))^2(1-\rho)]<c_k\). For k=3,4 there is only the first term. For k≥5, \(c_k/k\ge1/25\), so \(c_k/(kN)\ge(4/5)\rho\) and \(\rho\le1/80\), which prove the strict denominator inequality. Monotonicity supplies the upper bracket. Reading only the cubic term at that bracket gives the lower one.

There is also an elementary integral rule:
\[
 \operatorname{rad}(N)\mid j \quad\text{for any integer candidate }x=kN+j.
\]
For every odd r, pairing residues i and −i proves \(n\mid 2S_r\) and \(n+1\mid2S_r\), including the even-modulus midpoint (the factor 2 kills its contribution). Thus the monic equation implies \(N\mid x^k\). Its radical divides x, hence j. In particular the bracket and evenness alone exclude every power 3 through 26, since \(0<j<c_k<2\) there. For a fixed k the bracket and factor test give an explicit finite candidate rule: with \(f=\{c_k\}>0\), require \(N<2c_k^2/(kf)\), and in that interval check only multiples of \(\operatorname{rad}(N)\). The nonintegrality of \(c_k=(k-3)/12+1/(6k)\) supplies \(f\ge1/(6k)\).

## 2. A prime/Carmichael proof on the width register, not the base register

Suppose k≥5 is prime, or k is odd with the universal Fermat congruence \(a^k\equiv a\bmod k\) and \(k\not\equiv3\bmod12\). In these classes the fractional part of \(c_k\) is strictly greater than 1/6. The explicit width bound above yields \(N<k/12\) and \(j<k/12\). Reduce the **original balance** modulo k: every power becomes linear, so \(x\equiv N\bmod k\), i.e. \(j\equiv N\bmod k\). Thus j=N and \(x=(k+1)N\). But reading the cubic term at this value gives
\[
 c_k-N\le c_k[1-(1+1/k)^{-2}]<2c_k/k<1/6,
\]
which contradicts the fractional-part bound. The same proof applies to the stated Carmichael classes; it does not replace the cited theorem for the remaining composite exponents. This is a thin arithmetic gate that did not require a Bernoulli denominator or a numerical root isolation.

## 3. The shared operation behind the two attachments

On a symmetric pair about m, \(P(m+h)-P(m-h)\) keeps the odd Taylor terms, while \(P(m+h)+P(m-h)-2P(m)\) keeps the even terms. The consecutive balance uses the first projection, with a single extra middle term to pay for it. The [Pollock reflection-completion packet](../pollock_moore_solid_axes_20261209/README.md) uses the second, where a cubic gives the exact quadratic repair \(P(m+h)+P(m-h)-2P(m)=P''(m)h^2\). With a center between adjacent integers this replaces \(h^2\) by a triangular offset \(h(h+1)\) when differenced from the central pair. They are two readouts on the same reflection, not two unrelated coincidences of early values.

The graded polygonal board uses \(u=s-2,\ v=n-1\) and cell \(v+1+u\binom{v+1}{2}\). Weighting its two coordinates by a,b gives
\[
 \frac{1}{(1-z^a)(1-z^b)^2}+
 \frac{z^{a+b}}{(1-z^a)^2(1-z^b)^3}.
\]
This formula and the carry inverse are prior results. The alternate step here regrades a coordinate (three slots have weight b); it is not dilation of the numerical bases, which multiplies a k-power total by \(d^k\). Algebraically each of the two operations retains a different register: changing lengths/indices versus changing values.

## What the gap and free-base extensions add

- [Gap slopes](GAP_SLOPES.md): no fixed or sublinear gap works indefinitely for any fixed higher power, and finite limiting gap ratios obey an explicit lattice condition.
- [Cubic discriminant](CUBIC_DISCRIMINANT.md): a stronger exact theorem for cubes. Completing a quartic square rules out **all linear gaps** and forces more than `(36/sqrt(73)) n^2` omitted slots. A fixed-width smooth cubic or a rational free base does not evade the common-lattice condition.
- [Free diagonal](FREE_DIAGONAL.md): infinite primitive cubic identities, exact smallest-maximum witnesses in degrees 3, 4, and 5, and the cyclotomic recovery of the ordered polygonal grading.
- [Exact replay](replay.js): 2,088 rational bracket checks, 8,288 cubic-discriminant checks, three finite minimality tests, and an all-gap exact bounded search through negative cubic drift 120 (no positive rectangles; the proof of the lower bound is independent of that search).
