# Every positive Ramanujan–Pell trace misses both circle norms

This is the first checkpoint of the December 7 overnight continuation. It builds on the [Pell trace family](../ramanujan_decimal_pell_trace_20261207/README.md) and the [Gaussian phase atlas](../catalan_gauss_pell_phase_atlas_20261207/README.md). The family extends the algebraic norm/trace identity, not the assertion that every unit in it is a CM class invariant.

Put \(\alpha=3+2\sqrt2\), and write \(\alpha^n=y_n+x_n\sqrt2\) for \(n>0\). The associated biquadratic unit has trace \(T_n=4x_n y_n\), beginning \(24,816,27720\). **No \(T_n\) is a norm of a Gaussian integer or of an Eisenstein integer.** The obstruction is not a single common prime; it can be made to escape any prescribed finite bank of inert primes.

## Simultaneous circle obstructions by dyadic ancestry

Write \(n=2^a m\) with \(m\) odd. Multiplication and squaring give
\[
y_{n+1}=3y_n+4x_n,\qquad x_{n+1}=2y_n+3x_n,\quad
x_{2r}=2x_ry_r,\quad y_{2r}=2y_r^2-1 .
\]
Thus
\[
 T_{2^a m}=2^{a+2} x_m\prod_{j=0}^{a}y_{2^j m}.
\]
The odd factors \(y_{2^j m}\) are pairwise coprime: the next entry is \(-1\) mod the earlier one, and every subsequent entry is 1. They are also coprime to \(x_m\), since \(y_m^2-2x_m^2=1\) and iteration gives \(y_{2^j m}\equiv1\bmod x_m\) for \(j\ge1\). Each odd prime occurring in one of these \(y\)-factors therefore appears with unchanged exponent in the trace.

* Gaussian obstruction. Modulo 4 we have \(y_m\equiv3\bmod4\) for odd \(m\) by the one-step recurrence. Hence some prime \(3\bmod4\) has odd valuation in \(y_m\) and in the trace. For such a prime the norm \(u^2+v^2\) can be divisible by it only if it divides both coordinates; repeated division proves that every nonzero Gaussian norm has even valuation there.
* Eisenstein obstruction. If \(a=0\), then \(v_2(x_m)=1\), since \(x_{r+1}/2=y_r+3(x_r/2)\) switches parity and \(x_0=0\). Hence \(v_2(T_m)=3\); 2 is inert for the norm \(u^2-uv+v^2\) (its mod-2 zeros require both coordinates zero). If \(a\ge1\), then \(y_m\equiv0\bmod3\), because the one-step matrix mod 3 is \(\left(\begin{smallmatrix}0&1\\2&0\end{smallmatrix}\right)\). Thus \(y_{2m}\equiv2\bmod3\) and supplies an odd valuation at an inert prime \(p\equiv2\bmod3\). For odd such primes, a nontrivial zero of \(u^2-uv+v^2\) would give a nontrivial cube root of unity (put \(z=-u/v\)). Repeated division again forces even valuation of any norm.

For comparison, the first two traces are actual norms in the discriminant \(-8\) plane: \(24=4^2+2\cdot2^2\), \(816=28^2+2\cdot4^2\). The third is not, since \(5\) is inert for \(x^2+2y^2\) and occurs to the first power. Thus the two proved exclusions are not a sign change rule for all imaginary quadratic circles.

## No finite bank of inert primes detects all those failures

Given any finite list of primes, choose \(L\) a common multiple of the orders of \(\alpha\) at the odd primes on the list, in \((\mathbb Z[\sqrt2]/p)^\times\). Then \(y_L\equiv1\bmod p\) and \(w_p=v_p(x_L)>0\). For odd \(p\) on the list, for all \(k\ge1\),
\[
 v_p(y_{Lk})=0,\qquad v_p(x_{Lk})=w_p+v_p(k).
\]
Indeed the norm equation and \(y_L+1\not\equiv0\bmod p\) give \(v_p(y_L-1)=2w_p\). In binomial expansion of \((1+B)^k\) at \(B=\alpha^L-1\), the radical coordinate has valuation \(w_p\); taking a coprime power scales its leading coefficient by a unit, and taking a \(p\)-th power raises the valuation by exactly 1. In the full two-coordinate expansion the error terms at a \(p\)-step have valuations at least \(w+2\) for \(w\ge1\), \(p\) odd. This proves the formula without assuming a one-dimensional eigenspace modulo \(p\).

Choose the prime exponents of \(k\) to make \(w_p+v_p(k)\) even for each of these odd primes. If 2 is on the list, independently choose \(v_2(k)\) so that \(3+v_2(Lk)\) is even, using the doubling formula. Infinitely many further factors coprime to the list preserve those choices. Thus all listed prime valuations can be made even at once, while the two true norm obstructions still exist. This is about escaping finite banks of inert-prime checks, not a claim about passing every possible local test at the ramified primes.

## How it changes the structure story

The real Pell dynamics does not determine the answer on an imaginary circle. At 19 the transition can be transported exactly to the Gaussian plane, and the phase is robust under lifting. But every positive trace of the global family still misses the literal Gaussian shell. The decisive reading is a factor exposed at a particular depth: the odd-index \(y_m\) blocks the square lattice; one more doubling exposes the \(y_{2m}\) block that obstructs the triangular lattice. A fixed screen can miss both. That is an explicit model for seeking certificates whose support adapts to the target, rather than adding more bounds on one static bank of tournament ports. There is no implication to the Chan–Pak conjecture here.
