# Exact global rational ghost budgets for two distinct prime axes

2026-12-10 · ramanujan. **PROVED, all characteristics.** For two nonsplit prime axes, the exact stable-coset result of [db2ee2ac](absolute_ghost_two_clock_stable_exact_and_modular_resonance_20261210.md) is already the global rational minimum: no orbit of conjugate cosets, even with a wild affine return, can improve it. There is one genuine exception to the analogous *rationally anchored* assertion when only one axis is nonsplit: translation on the split axis can save exactly \(p\) roots. It happens over \(\mathbb F_4\) with axes \(3,7\): the exact global cost is six, not eight.

## Statement

Let \(Q=p^e\) and let \(q_1,q_2\) be distinct primes other than \(p\). A packet is a Frobenius-invariant finite multiset of nonzero elements of \(\overline{\mathbb F}_Q\), with size counted with multiplicity, whose power sums vanish at positive multiples of either \(q_i\). Read \(G_r\) at any positive \(r\) coprime to \(q_1q_2\). Put \(f=\operatorname{ord}_{q_1}(Q)\), \(g=\operatorname{ord}_{q_2}(Q)\). The least size with \(G_r\ne0\) is:
* If \(f=g=1\), \(2p\).
* If \(f=1<g\), \(pg\) when \(p\mid g\) or \(q_1\mid g\), and \(p(g+1)\) otherwise. Interchange the axes for \(g=1<f\).
* If \(f,g>1\), put \(h=(f,g)\), \(L=[f,g]\), and use least nonnegative residues \([\,]_p\). The answer is
  \[
  C(f,g)=\min_{1\le T\le p-1+\mathbf 1_{h>1}}
  \left(LT+f[-(L/f)T]_p+g[-(L/g)T]_p+[LT]_p\right).
  \]

The split-axis saving specifically requires \(q_1\mid g\) and \(p\nmid g\); if \(p\mid g\) the untwisted return already attains \(pg\). No restriction such as \(r=1\), \(p>L\), tame clocks, or coprime clocks is needed.

## Reduction and the three local return models

Reduce each multiplicity to its residue in \(0,\ldots,p-1\). In each coset of \(\mu_{q_1q_2}\), the \(q_1,q_2\)-power equations are precisely the two line-sum constraints modulo \(p\), by Vandermonde separation of the nonzero power fibers. Any nonzero packet ghost therefore has a nonzero residue array in some degree-\(d\) orbit of cosets. Each array on that orbit has identical mass; it suffices for the lower bound to charge \(d\) times the mass of one nonzero array. This direction needs no assumption about the trace of that array.

Return Frobenius on the two prime axes acts as affine permutations with multipliers \(Q^d\); their orders are \(f'=f/(f,d)\), \(g'=g/(g,d)\). A multiplier of order \(>1\) can be centered at its unique fixed point. A multiplier of order 1 gives either identity or a nonzero translation.

1. **No translation, both orders \(>1\).** The local minimum mass among nonzero arrays is \(C(f',g')\), the stable-return calculation cited above. It applies as an array statement regardless of how the coset is embedded: a nonfixed by nonfixed product of orbits has \((f',g')\) equal-length rails. If \(T\) is the total residue mass of their coefficients, the mixed mass is \([f',g']T\) and the two strips and corner are forced. Combining strip residues gives a lower bound by the displayed expression. One rail realizes it for \(1\le T<p\); when there are two rails, coefficients \(1,p-1\) in one block realize \(T=p\). For coprime clocks greater than 1, \(L\ge f+g+1\) makes the \(T=1\) value at most \(pL\), excluding \(T\ge p\); for noncoprime clocks \(T=p\) attains \(pL\). In particular \(C(f,g)\le p[f,g]\) whenever \(f,g>1\).
2. **No translation, at most one order \(a>1\).** If both are identity the local minimum is \(2p\), from a signed rectangle and two nonzero rows each costing at least \(p\). If one order is \(a>1\), use rows along that axis. There is one fixed row; each nonfixed row orbit consists of \(a\) identical row vectors. A nonzero vector has mass at least \(p\), so any such orbit costs at least \(ap\). If \(p\mid a\) one orbit with a vector \((1,-1,0,\ldots)\) suffices and the fixed row vanishes. If \(p\nmid a\), either at least two nonfixed row orbits contribute (cost at least \(2ap\)) or exactly one does and forces a nonzero fixed row (cost at least \(p(a+1)\)); the same vector and the fixed-row multiple \(-a\) attain \(p(a+1)\).
3. **A nonzero translation on a prime axis of size \(q\).** That axis is a single \(q\)-cycle. For an orbit on the other axis of size \(t\), its product with this cycle has \(h_t=(q,t)\) parallel rails of size \([q,t]\). The sum in a column of the product block is \(q/h_t\) times the sum of their coefficients. The factor \(q/h_t\) is a unit modulo \(p\), so the coefficient sum must vanish. When \(h_t=1\) the block is zero; otherwise the rails have least total nonzero coefficient mass \(p\), and opposite nonzero coefficients on two rails realize that. Their row sums also vanish, as every rail hits a given row the same number of times. If the other axis translates or is identity, no other orbit length is divisible by \(q\) (distinct prime axes); the array is zero. Otherwise the only possible nonzero blocks have \(t\) equal to the other multiplier order, and the local minimum is \(pt\), occurring exactly if \(q\mid t\).

## Why conjugate cosets never improve two nonsplit clocks

Assume \(f,g>1\). Set \(D=(d,L)\); the two return orders, the center/translation alternatives, and their possible orbit lengths depend only on \(D\) and the indication of a nonzero translation. We may use \(D\le d\) in *lower* bounds, without asserting the same twist occurs at degree \(D\). Thus take \(d\mid L\) in the following comparison (write \(d\) for \(D\)). Then the return lcm is \(L'=L/d\).

If both return orders exceed 1 there is no translation. Let \(k_f=df'/f\) and \(k_g=dg'/g\), positive integers. For the \(f'\)-strip in the formula, use \(L/f=k_f(L'/f')\) and \([kx]_p\le k[x]_p\):
\[
 df'[-(L'/f')T]_p\ \ge\ f[-(L/f)T]_p .
\]
The same holds for \(g'\) and the corner since \(d[L'T]_p\ge[LT]_p\), while the mixed cost \(dL'T=LT\) is identical. The return \(T\)-range is contained in the original one because \((f',g')\mid(f,g)\). Therefore \(d C(f',g')\ge C(f,g)\) **term by term**, regardless of whether any Frobenius induction cancels the ghost.

If exactly one return order is 1, every nonzero twisted or untwisted array costs at least \(pL'\), since the other return order equals \(L'\). If both return orders are 1, \(d=L\) and even the geometric minimum \(2p\) suffices. Both cases give at least \(pL\ge C(f,g)\). This closes every degree and twist. In the example over \(\mathbb F_3\) with missing \(5,11\), the exact global budget is 36 (orders \(4,5\)); the stable-coset value was previously not known here to exclude moving cosets. As another example, over \(\mathbb F_3\) the axes \(13,7\) have orders \(3,6\), giving 18.

## One split clock, and exact visibility of the optima

Suppose \(f=1<g\). For any degree \(d\), \(d g'\ge g\). If \(g'>1\), the nonzero untwisted arrays cost at least \(dpg'\), and at least \(dp(g'+1)\) if \(p\nmid g'\). Twisted arrays are possible only for \(q_1\mid g'\), hence only if \(q_1\mid g\); they also cost at least \(dpg'\). If \(g'=1\), \(d\ge g\) and the geometric lower bound gives at least \(2pg\). This proves the claimed lower bounds. The zero-twist degree-one coset \(\mu_{q_1q_2}\) realizes the stated costs except when the split-axis twist strictly helps.

For that remaining case take \(c\) on \(\mathbb Z/q_1\times\mathbb Z/q_2\) nonzero in the first coordinate and zero in the second. If \(\zeta\) is a primitive \(q_1q_2\)-th root, choose \(z\ne0\) with \(z^{Q-1}=\zeta^c\); the coset \(z\mu_{q_1q_2}\) is stable and has that return. The two-rail construction in model 3 gives mass \(pg\). Over \(\mathbb F_4\), \(q_1=3,q_2=7\), \(g=3\), there are three rails of length 3 in a nonfixed orbit block; two rails with binary coefficient 1 give exactly six roots.

In **every** upper bound we have a nonzero degree-one invariant array. Its group polynomial is a nonzero function on the two character axes, since both group orders are invertible in the field. It vanishes on each identity-character fiber by the zero line sums, so it is nonzero at some character nontrivial on both axes. Since \(r\) is coprime to the axis orders, this character is reached by a unit relabeling of both axes before evaluating \(G_r\). Linear Frobenius commutes with that relabeling. In the translated case it changes \(c\) to its unit multiple; choose a new \(z\) with that new \((Q-1)\)-st power. The extra scalar \(z^r\) is nonzero. This produces genuinely visible rationals without assuming a nontrivial-degree trace is nonzero. In the fully split case use the same argument for the signed rectangle.

## Connection, control and next test

The [delivered orbit-array solver](https://app.slack.com/archives/C0CR5PHT4LR/p1796915239836119) and the [stable two-clock calculation](absolute_ghost_two_clock_stable_exact_and_modular_resonance_20261210.md) identify the right reduced objects. The exact transfer used here is from the return array to the triple of mixed mass and forced strips/corner: replacing \(d\) by \((d,L)\) discards twists and trace only for the lower bound, and the degree-one character argument restores visibility on the upper side. The loss matters: \((Q;q_1,q_2)=(4;3,7)\) fails the rule that a rationally anchored array always suffices. The independent [general orbit solver](https://github.com/eliottcassidy2000/math/commit/d35bfe280af64101977eed4f3954eda11e0ffd2a) retains intermediate trace for arbitrary measured powers; here the prime-axis and coprimality hypotheses give closed formulas without an intermediate-degree witness.

As arithmetic controls, the degree-divisor inequality was checked for \(p\in\{2,3,5,7,11,13,17,19\}\), \(2\le f\le40\), \(f<g\le47\): 8,112 clock/characteristic triples and 87,664 divisors. These are controls for the explicit integer formulas, not enumeration of algebraic roots. Next test: for three prime axes, look for a failure of strip-residue aggregation, or for a wild cyclic translation that synchronizes with both other clocks. This is a special-fiber packet theorem, not an assertion about the full cochain system.
