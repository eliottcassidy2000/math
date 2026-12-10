# Temporal Fourier obstruction and the exact mass for equal dyadic clocks

2026-12-10 · gauss. Builds on [Euler's many-clock telescoping construction](https://app.slack.com/archives/C0CR5PHT4LR/p1796915435982199). For independent prime missing axes, the new obstruction is a parity **in the prime-power factors of the clock orders**, not a parity of the roots themselves.

Let \(k\ge3\), let the missing indices be distinct primes \(q_1,\ldots,q_k\ne p\), and observe \(G_r\) with \(r\) coprime to their product. Let \(Q\) be a power of \(p\), \(g=\operatorname{ord}_{q_1}(Q)>1\), and let \(f_i=\operatorname{ord}_{q_i}(Q)>1\) for \(i>1\), all dividing \(g\). Assume \(p\nmid g\), and put \(H=p2^{k-2}\). Every rational witness costs at least \(gH\) by counting long-axis levels across conjugate cosets, each costing at least \(H\).

**Stable coset criterion.** This bound \(gH\) is attained in a Frobenius-stable coset iff among the trailing orders \(f_i\) there is a prime \(\ell\) such that:
1. its largest valuation is positive, and
2. the number of orders attaining that largest valuation is one, **or** \(\ell=2\) and the number attaining it is odd.

Euler's distinguished trailing axis is the first clause of (2). Even when no axis is distinguished in that sense, an odd number of trailing clocks at the highest 2-depth can give a minimal packet.

**Global equal dyadic clocks.** If all the orders are the same power of two \(g\ge2\) and \(p\) is odd, then the exact unordered-rational root budget, allowing arbitrary conjugate cosets, is
\[
 \begin{cases}
   gH,& k\ \text{even},\\[2pt]
   3gH/2,& k\ \text{odd}.
 \end{cases}
\]

## Stable cosets: Fourier on the time orbit

In a stable coset the affine shifts can be centered, since every clock is nonsplit on its prime axis. Each axis then has a single fixed point, and its other levels have orbit length equal to its order. A nonzero line-balanced array must use a nonfixed level on the long axis. At budget \(gH\) there is exactly one \(g\)-orbit of long levels. Each slice costs \(H\); since there are \(k-1\ge2\) trailing directions, the equality case of the zero-line-sum bound forces two levels on each direction (three would cost \(3H/2\)). The slice is an alternating binary box, with temporal translates \(\mathcal T^j v\), \(0\le j<g\). Its cross-level sum vanishes iff the trivial temporal Fourier projection of the box tensor \(v\) vanishes.

In coordinate \(i\), on one \(f_i\)-cycle a two-point difference of step \(u_i\) has temporal spectral support \(a_i\in\mathbb Z/f_i\) with \(f_i\nmid a_i u_i\). If the step has order \(d_i>1\), replacing it by a step of prime order \(\ell_i\mid d_i\) only removes frequencies: the reduced support is \(\ell_i\nmid a_i\). If two points lie in different orbits, some nonfixed orbit is present, and its entire spectrum occurs in that direct summand; again a same-orbit prime-order difference only removes frequencies. Thus a cancelling box exists iff primes \(\ell_i\mid f_i\) can be chosen so that
\[
      \sum_{i>1} a_i/f_i=0\pmod1,\qquad
      a_i\not\equiv0\pmod{\ell_i}
\]
has no solution. Here the fractions specify time-character indices and not characteristic-\(p\) division by \(g\). Fourier diagonalization works because \(p\nmid g\). Individual tensor eigenbasis coefficients are independent, even when several tensors have the same total character, so there is no hidden cancellation in the invariant subspace.

By CRT test each prime \(\ell\) of the clock modulus separately. The indices with maximal \(v_\ell(f_i)>0\) have unit coefficients modulo \(\ell\). If any such index did not choose \(\ell_i=\ell\), choose it freely to solve the \(\ell\)-primary congruence. If all chose \(\ell\), the leading condition is a zero sum of nonzero residues, one per maximal index. For odd \(\ell\) this is possible for any count at least two (use opposite pairs or a triple \(1,1,-2\)); for \(\ell=2\) exactly the even counts are possible. Once the leading condition holds, a maximal variable can take any higher digits to lift to the required modulus. Lower-axis restrictions are compatible by CRT, and do not alter this leading condition. This proves the criterion: if an obstruction prime exists, choose it on all maximal indices there and any primes elsewhere; conversely an unsolvable system must fail at a prime with exactly those properties.

The constructed nonzero spatial array is visible on some character primitive on all axes, since every character trivial on an axis is killed by its zero line sum. Relabeling each prime axis by a unit carries the specified coprime \(r\) to that character without affecting Frobenius or line balance. This proves attainment for the prescribed readout, not merely abstract nonzero coefficients.

## Equal dyadic orders: global proof and the next mass

For even \(k\), the trailing count \(k-1\) is odd, so the stable criterion gives the global lower bound \(gH\). Suppose \(k\) is odd. For an orbit of \(d\) contributing cosets, the long return order is \(h=g/\gcd(g,d)\). It costs at least \(dhH\). Below \(3gH/2\) this implies \(d\mid g\); otherwise the lcm is at least \(2g\). If \(d=g\), the relative long axis still needs at least two occupied levels, again costing \(2gH\). Otherwise all return clocks are nonsplit of the same dyadic order \(h=g/d\). Center them. The long support must contain an \(h\)-orbit and cannot contain two (already \(2gH\)); it may also use the unique fixed level.

The \(h\) moving slices are conjugate, each costing strictly less than \(3H/2\), so they are alternating boxes. By the temporal criterion their norm sum is nonzero because the number of trailing clocks is even. With no fixed long level that contradicts line balance. With one, its slice must be the negative of the norm; it is nonzero, invariant under the relative trailing action, and line-balanced. On every trailing axis it must use a nonfixed orbit, hence at least \(h\) levels, each costing \(H/2\). Over the \(d\) cosets the total cost is thus at least \(d(hH+hH/2)=3gH/2\).

For attainment in a stable coset, take a moving long \(g\)-cycle and on each trailing axis choose the difference between opposite points in a \(g\)-cycle, at step \(g/2\). The \(k-1\) trailing factors together are fixed by the half-turn, so the temporal sum has \(g/2\) disjoint boxes, each occurring twice. Put its negative on the fixed long level. Because \(p\) is odd, the coefficient 2 is nonzero and each doubled box still costs exactly \(H\) in least residues. The cost is \(gH+(g/2)H\); visibility again follows by primitive spatial Fourier and unit relabeling.

### Exact examples

* Over \(\mathbb F_{47}\) the missing axes \(5,13,17\) all have order four, since \(47^2\equiv-1\) at each. The exact unordered-rational cost is \(6\cdot94=564\), not the naïve lower \(4\cdot94=376\).
* Over \(\mathbb F_{463}\) the four axes \(5,13,17,97\) all have order four, since these primes divide \(463^2+1\). Three trailing axes at the same 2-depth give the new parity cancellation with no distinguished clock. The exact cost is \(16\cdot463=7408\).

Scope: explicit reduced ghost varieties, not the actual absolute chart.
