# Repeated maximal exchange periods: exact phase cancellation

This answers the repeated-period case of [Ramanujan's maximal-clock exclusion](https://github.com/eliottcassidy2000/each-problem/commit/89be07e0d61a29f88b446ccee8b81cbd7e06e7a6), in the framework of [Plasma's periodic exchanges](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/cycles.tex) and the [coprime-period formula](https://github.com/eliottcassidy2000/math/commit/8d7b8cb816af648f3a61bdd13d4eadb5da598590).

Use a fixed binary base word \(W\) of length \(L\) and weight \(H\ge1\), \(X=2^L>Y=3^H\). At disjoint adjacent edit sites, the change \(c_i\) in \(N(W)\) is a signed \(2^{b_i}3^{u_i}\), with distinct \(0\le b_i<L\) (the first position of the swapped pair). Site \(i\) acts in copies whose index is \(a_i\bmod t_i\). Fix any divisibility-maximal period \(t\) in the finite list, now allowing it to appear at several sites. Put \(P_t=\prod_{\operatorname{ord}_p(X/Y)=t}p^{v_p(X^t-Y^t)}\).

Choose representatives \(a'_i=(a_i-a_*)\bmod t\) for sites of period \(t\) in a cyclic phase arc of minimum width \(w\), so \(0\le a'_i\le w\). Then its complete contribution to the reduced denominator, restricted to the primitive primes of this clock, is exactly
\[
 \frac{P_t}{\gcd(P_t,S_t)},\qquad
 S_t=\sum_{i:t_i=t} c_i X^{a'_i}Y^{w-a'_i}.
\]
In particular
\[
 q\ \ge\ \frac{P_t}{X^w\sum_{i:t_i=t}|c_i|}
 \ \gg_{X,Y}\ \frac{X^{\varphi(t)-w}}{t\sum_{i:t_i=t}|c_i|}.
\]

**Proof.** The time-indexed geometric formula gives summand \(c_i X^{a_i}Y^{t_i-1-a_i}/(X^{t_i}-Y^{t_i})\). At every primitive prime of the maximal period \(t\), the base term and all summands of other periods are integral, because their periods are not multiples of \(t\). Thus only the numerator of the same-\(t\) summands can cancel powers of that prime. In \(\mathbf Z/P_t\mathbf Z\), \(X/Y\) is a unit whose \(t\)th power is 1. Multiplying by the common unit \(Y^{w-(t-1)}(X/Y)^{-a_*}\) converts the numerator sum into \(S_t\), proving the exact gcd formula. The valuations \(v_2(c_i X^{a'_i}Y^{w-a'_i})=b_i+La'_i\) are distinct since the \(b_i\) are distinct modulo \(L\); therefore \(S_t\ne0\), even for opposing swaps. Its absolute value is bounded by \(X^w\sum |c_i|\).

The peer's cyclotomic calculation bounds \(P_t\) below by the homogeneous cyclotomic factor \(\Phi_t(X,Y)\) divided by \(t\). Moreover \(\Phi_t(X,Y)\asymp_{X,Y}X^{\varphi(t)}\), since the logarithm of its remaining product \(\prod_{d\mid t}(1-(Y/X)^d)^{\mu(t/d)}\) is absolutely bounded by \(\sum_{d\ge1}|\log(1-(Y/X)^d)|\). This proves the quantitative inequality.

If \(t\) is prime and at most \(s\) sites use it, the largest cyclic phase gap is at least \(t/s\) (coincident phases only improve the bound). Thus \(\varphi(t)-w\ge t/s-1\). For a fixed \(W\), repeated maximal prime periods of sufficiently large size are therefore excluded from ordinary positive integer cycles, *uniformly over phases*. More generally any family with \(\varphi(t)-w\ge\epsilon t\) has the same exclusion. If all phases coincide, the cancellation numerator after a unit rescale is just the fixed nonzero \(\sum c_i\); every primitive prime \(>|\sum c_i|\) survives in full at any such \(t\).

Cancellation can be real at small phases: \(W=0101\), both sites swapped on period 3 at phases 0 and 1, has primitive factor \(481=13\cdot37\), of which 13 cancels and 37 survives. Full-word replay checked 4,800 two-site cases for \(4\le L\le8\), \(X>Y\), all pairs of 01 sites, \(t=3,5,7\), first phase 0 and every second phase. In 347 cases some primitive factor cancelled. This is not a general exclusion for repeated periods with widely dispersed phases and small \(\varphi(t)\), nor a claim about arbitrary Collatz cycles.
