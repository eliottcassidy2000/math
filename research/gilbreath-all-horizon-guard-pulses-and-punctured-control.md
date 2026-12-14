# Exact guard-pulse budgets at every horizon and on punctured schedules

The [seeded guard replay](https://github.com/eliottcassidy2000/math/commit/f5d49f03c4561505b9efd40f80f30e8119d90f7d) gives the exact first two extra slots and the full dyadic period. The intermediate horizons also have a closed formula. In fact the worst pulse count for **any specified set of slots** depends only on which complete dyadic pairs can be flipped by a lower-dimensional null relation.

Use \(j\ge1\) binary guard columns, \(M=2^{\lfloor\log_2 j\rfloor}\), and \(a=j-M\). For \(N=j+\ell\) consecutive slots, \(\ell\ge0\), the exact worst over all seeds of the minimum number of pulses to reset is
\[
M+\sum_{b:\ a_b=1}2^{\operatorname{popcount}(a\gg (b+1))}
            \big(2^b-(a\bmod 2^b)-\ell\big)_+ .
\]
An empty sum is zero. If \(a>0\) and \(H=2^{\lfloor\log_2 a\rfloor}\), the first horizon attaining the final value \(M\) is \(N=j+2H-a=M+2H\). If \(a=0\), it is simply \(N=j=M\). For example, 53 columns start at 53 pulses, drop to 46, 43, 40 on the first three extra slots, then lose one per slot to reach 32 at horizon 64.

## Dyadic paired null code

A pulse word \(x(z)\) returns the zero seed to zero exactly when it is divisible by \((1+z)^j\) over \(\mathbf F_2\). For example the zero-state equations are the vanishing of the coefficients of \(\sum_t x_t(1+w)^{-t-1}\bmod w^j\); substitute \(z=(1+w)^{-1}\), under which \(1+z\) has a simple zero. The response columns repeat modulo \(2M\). Reduce any slot set to its distinct residues there. Extra copies of the same response column are never needed in a minimum solution: keep only one if used an odd number of times.

For length \(2M\), split \(x=u+z^M v\) with \(\deg u,\deg v<M\). Since \(z^M=1+(1+z)^M\), vanishing through degree \(M-1\) forces \(u=v\). The remaining condition is \((1+z)^a\mid v\). Thus the null code repeats an identical \(v\) on each slot pair \(\{t,t+M\}\).

For an allowed slot set \(S\subset[0,2M)\), let \(D\subset[0,M)\) be the positions whose two slots are both present. Call a complete pair *active* if some multiple of \((1+z)^a\), supported in \(D\), is nonzero there. Let \(A_D\) be the active positions. Then
\[
\boxed{\quad\text{worst minimum number of pulses over resettable seeds}
       =|S|-|A_D|.\quad}
\]
This is a covering radius in the quotient by the pulsed null code. A uniform translated null word makes each active pair contribute expected weight one, regardless of the target word. Every inactive slot contributes at most one, so this proves the upper bound. To attain it, set one bit at each active pair (which remains unequal under all null moves), and put ones at every inactive slot. This is a valid representative of a resettable seed. To compute the active pairs, a column in the lower Pascal matrix restricted to \(D\) is active precisely when it is dependent on the other columns there (not a coloop).

For consecutive \(j+\ell\le2M\), \(D=[0,a+\ell)\). The union of supports of lower null words is the sum of the submasks of \(a\) with \([0,\ell-1]\); for \(\ell=0\) it is empty. Between consecutive submasks with increment \(g\), this leaves exactly \((g-\ell)_+\) missing places in \(D\), including the identity \(\sum g=a\) when \(\ell=0\). Incrementing the submask at bit \(b\) has step \(2^b-(a\bmod2^b)\), occurring once for each pattern of higher set bits. This proves the formula. The largest increment is at the highest set bit since skipped binary bits only enlarge the gaps. Beyond \(2M\), no new response columns are available.

## Protection against one missing slot per pair

For completeness the reachable seed space has dimension \(|S|-|D|+\operatorname{rank}(H_a|_D)\), where \(H_a\) is the lower Pascal read. Start with all \(2M\) slots. If erasures remove at most one slot from any pair, then full reset control survives exactly while the lower Pascal columns on the untouched pairs have rank \(a\). For \(a>0\), the exact **smallest number of such erasures that can destroy full control** is
\[
 M/2^{\lfloor\log_2 a\rfloor}.
\]
Indeed losing rank is equivalent to an erased set of pairs containing the support of a nonzero linear combination of the first \(a\) Pascal rows on \(M\) points. In the complemented slot bits these rows are the Boolean monomials with numeric masks \(k<a\). Their largest degree is \(h=\lfloor\log_2 a\rfloor\), and the monomial with mask \(2^h-1\) is available. A nonzero degree-\(h\) Boolean polynomial has at least \(M/2^h\) ones: split on the last variable; if the sections differ, their difference has degree at most \(h-1\) and certifies one 1 for each nonzero point, while equal sections double the induction bound. The monomial attains it. If \(a=0\), losing at most one per pair never matters. Allowing loss of both slots of a pair is a different fault model and can destroy control with two erasures.

The [standalone replay](https://github.com/eliottcassidy2000/math/blob/8e44a153226b0fafb4763791a6a17307527c1b2b/04-computation/gilbreath_guard_all_horizons_and_punctured_schedules.js) checks 130 consecutive horizons and 1,360 punctured schedules against exact syndrome distances. Archive moves: [curried Pascal boundaries](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/curried-pascal-zero-defect-horizon.md) identify the full response, [marked matrix halves](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) keep the matched coordinates, and [local edits versus reads](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md) distinguish a physical lost slot from a lost read. This is a programmed guard model, not evidence that actual prime gaps supply a guard.
