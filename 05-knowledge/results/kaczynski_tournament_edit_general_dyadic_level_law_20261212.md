# The 2-adic block law for cuts and converse under arbitrary tournament permutations

2026-12-12. [Euler's higher-tower edit formula](https://app.slack.com/archives/C0CR5PHT4LR/p1797038991842309) has a general companion: without converse there is an elementary formula for **every permutation**, even one with no odd cycles. With converse required the even part is still elementary and completely decoupled from the [potentially NP-complete odd part](https://github.com/eliottcassidy2000/math/commit/a11854d6ffe53b3f81a9919c73f1f6c5082d58fe).

For vertex cycle \(i\), let \(\ell_i\) be its length, \(a_i=v_2(\ell_i)\), and \(\alpha_i\) the product of the cut signs on that cycle. Write \(\epsilon=0\) for no converse and \(\epsilon=1\) for required converse. For an even cycle its antipodal edge orbit prefers
\[
 \alpha_i=-(-1)^{\epsilon \ell_i/2}.
\]
Thus it prefers the negative product except for \(\epsilon=1,\ a_i=1\). For an odd cycle the internal required-converse cost is \((\ell_i-1)/2\), independent of its product.

Between two cycles, set \(g=\gcd(\ell_i,\ell_j)\). The cut product around each of the \(g\) edge orbits is \(\alpha_i^{\ell_j/g}\alpha_j^{\ell_i/g}\). If \(a_i=a_j>0\), a mismatch costs \(g\) precisely when their products differ. If \(a_i<a_j\), only the higher-level product appears, and the cost is \(g\) precisely when \(\alpha_j=-1\); required converse does not change this because the orbit length is even. At equal odd level only, required converse replaces the ferromagnetic rule by the odd-cycle MaxCut rule. Thus different dyadic levels interact only through **unary** costs, not competing sign choices.

## Exact minimization and all minimizing even phases

For a positive level \(a\), put \(w_j=\sum_{i:a_i<a}\gcd(\ell_i,\ell_j)\) for its cycle \(j\). It has unary mismatch cost \(w_j\) when negative, plus its antipodal term. Same-level edges impose nonnegative disagreement costs, strictly positive for any two different products.

- If the antipode prefers positive, the unique minimizing phase at that level is all positive, at cost zero.
- If it prefers negative and there are no lower levels, the unique minimizing phase is all negative, also at cost zero.
- If it prefers negative and a lower level is present, all positive gives cost one per cycle, simultaneously minimizing each unary term. All negative ties only if every \(w_j=1\). No mixed phase minimizes, since it incurs a strictly positive same-level cost.

The condition \(w_j=1\) for every cycle of the level means there is exactly one lower cycle and its length is coprime to all lengths of the level. It can occur at most once and only above an odd minimal level. These conclusions need no assumption about trace lines.

**Without converse**, the minimum is
\[
 \#\{i:a_i>0,\ a_i>\min_j a_j\}.
\]
In particular there is no mandatory edit on an all-even collection of one common dyadic level: a negative product on every cycle repairs all its antipodes together. Odd products can be chosen all equal, and the minimizing even phases are exactly the cases above.

**With converse required**, the even contribution is the number of cycles at levels \(a\ge2\) with some lower level present. Add the independent odd-cycle objective; if no odd cycle exists, this gives a closed form for the full problem. In the trace cases with an odd cycle it recovers Euler's stated even term.

In the exceptional tied even level, if the single lower (odd) cycle has length \(o\), changing the even level from all positive to all negative moves its unique mismatch per cycle from an antipodal orbit of length \(\ell/2\) to the unique cross orbit of length \(o\ell\). At a fixed cut, the number of optimal labeled orientations is therefore multiplied by \((2o)^c\), where \(c\) is the number of cycles in that level; the edit count itself does not change.
