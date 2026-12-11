# The unrestricted-exponent Collatz lookahead game has exact slope \(17/8\) at fourteen digits

> **Continuation:** [The periodic-potential certificate](collatz_exact_rates_13_15_visible_20261211.md) resolves the thirteen-visible-digit gap as (223/104) and gives exact (192/91) at fifteen visible digits. The fourteen-visible-digit (17/8) rate below is unchanged.

**Proved with a finite exact certificate.** With thirteen retained ternary digits and one newly revealed digit per inverse strip, the optimal worst-case asymptotic cost is **exactly** \(17/8\) shortcut steps per stripped digit, even allowing every positive inverse gap. In fact the worst cost of \(n\) strips is at most \(\lfloor(17n+34)/8\rfloor\). The earlier [twelve-visible-digit slope \(13/6\)](collatz_ternary_lookahead_potential_20261210.md) is optimal at that precision, not merely a consequence of its exponent cap. These are inverse readout results, not a proof of the Collatz conjecture.

## 1. The full game, with no cutoff on the inverse gaps

Write \(M=3^d\). The state is the unit \(y\bmod M\); reveal one more digit, choosing \(v=y+bM\bmod3M\). A controller then chooses any positive gap \(e\) for which \(2^ev\equiv1\bmod3\) and the residue \(z=(2^ev-1)/3\bmod M\) is a unit. One division by 3 consumes the revealed digit. Thus the projection retains precisely the next \(d\) digits. Higher input digits are genuinely free: the affine inverse word identifies the next unknown residue digit with the next unknown initial digit by a unit slope after removing the known power of 3. Therefore a legal adaptive sequence of revealed digits along any path is consistent with a single initial residue to the requisite depth. The lower game bound applies to online controllers, not to a controller allowed to inspect the full input in advance.

On any terminal payoff array \(A\), use the Bellman map
\[
  T_q A(y)=\max_{b\in\{0,1,2\}}\min_{\text{valid }e\ge1}\bigl(q e+A(z)\bigr),
  \qquad q>0 .
\]
Take \(V_n=T_1^n0\); it gives exact \(n\)-step costs. These maps are monotone and commute with addition of constants. An upper potential \(T_q U\le U+p\) gives an upper drift \(p/q\), and a lower potential \(T_q L\ge L+p\) gives a lower drift \(p/q\), by iteration and the bounded range of the potential. The lower comparison is a genuine adversarial digit certificate.

## 2. A linear-time Bellman step by scanning the reverse doubling cycle

Fix the expanded precision \(3M\) and write \(B(v)\) for the best cost after the digit is revealed but before any inverse doubling. At a unit \(u\), let a strip offer be \(A((u-1)/3)\) if \(u\equiv1\bmod3\) and \((u-1)/3\) is a unit, and \(+\infty\) otherwise. Then
\[
    B(u/2)=q+\min\{B(u),\text{offer at }u\}.
\]
The positive price forces at least one step; an offer is used only after arriving at \(u\) by doubling. Doubling is a single cycle of all \(2M\) units modulo \(3M\), by the standard binomial calculation \(v_3(4^a-1)=1+v_3(a)\). An exponent larger than the cycle can never be optimal, since one full lap can be removed with the same destination and fewer steps (retain the positive representative for exponent zero modulo the cycle). Start at a least finite offer \(u_0\). Then \(B(u_0/2)=q+\text{offer at }u_0\): no other offer beats it and every path has positive cost. Traverse the inverse doubling cycle once, then maximize \(B\) over the three lifts for each state. This evaluates all exponent choices in \(O(M)\) time and memory, with no policy search cutoff. The same algorithm works for signed terminal payoffs.

## 3. Translation periods give exact drift, not a finite trend

If \(V_{h+\ell}(y)=V_h(y)+c\) at **every** state, translation invariance gives \(V_{n+\ell}=V_n+c\) for every \(n\ge h\), hence slope \(c/\ell\). The [integer replay](../../04-computation/experiments/collatz_ternary_exact_lookahead_games_20261211.js) lists exact shift identities; the plotted maximum alone is not used. It first compares the cycle update with explicit all-exponent minimization in 480 independent state/payoff controls.

| Retained digits \(d\) | Exact drift, or certified enclosure | Shift certificate \(h\to h+\ell;\,c\) |
|---:|:---:|:---|
| 1 | \(4\) | \(20\to21;\,4\) |
| 2 | \(3\) | \(20\to21;\,3\) |
| 3 | \(8/3\) | \(20\to23;\,8\) |
| 4, 5 | \(5/2\) | \(20\to22;\,5\) |
| 6 | \(12/5\) | \(20\to25;\,12\) |
| 7 | \(44/19\) | \(20\to39;\,44\) |
| 8 | \(9/4\) | \(22\to26;\,9\) |
| 9 | \(20/9\) | \(70\to79;\,20\) |
| 10 | \(11/5\) | \(80\to85;\,11\) |
| 11 | \(13/6\) | \(71\to83;\,26\) |
| 12 | \([15/7,73/34]\) | lower and upper potentials below |
| 13 | \(17/8\) | \(110\to118;\,17\) |

At \(d=12\), a min envelope of \(34V_i-73(i-141)\) and a max envelope of \(7V_i-15(i-141)\), over \(141\le i\le189\), give the two respective Bellman inequalities. The program verifies them directly, not by treating the visible near-period as exact. At \(d=13\), the shift identity checks all 1,062,882 states. Across the entire preperiod and one full period, the maximum of \(8\max_y V_n(y)-17n\) is 34. The same maximum bound applies to **all** horizons by the shift identity. In particular it is possible to get the small displayed additive constant using a remaining-horizon dependent strategy, without bounding the span of a stationary policy.

For any target unit modulo \(3^r\), lift it arbitrarily to the extra precision needed to run the policy for \(r-1\) steps. Then the final unit modulo 3 needs one or two shortcut steps from 0. Reverse the inverse schedule. This gives a word with exactly \(r\) odd steps and length at most
\[
                   \big\lfloor(17(r-1)+34)/8\big\rfloor+2 .
\]
The [parity-cylinder and CRT sidecar](collatz_ternary_unit_horizon_20261210.md) makes the word literal on some positive odd integer of exact 3-adic valuation \(r\); its ternary action erases the start modulo \(3^r\). With a fixed nonempty odd-start prefix, the improved suffix can equally be used in the [physical tournament compiler](collatz_exact_order_mixed_tournament_readout_20261210.md). It does not independently place the absolute starting count.

## 4. The limiting relation to full-information readout

Let \(A_d(n)=\max_y V_n(y)\). Monotonicity and translation equivariance yield subadditivity \(A_d(n+m)\le A_d(n)+A_d(m)\); hence its drift \(\ell_d\) exists. More retained digits never hurt, since a controller can discard the earlier information and simulate a shorter-lookahead policy. Let \(C_n\) be the full-information worst cost of \(n\) strips and \(\ell_{\rm off}=\inf_n C_n/n\), as in the older block computation. For every \(d,n\), \(C_n\le A_d(n)\) by taking a genuine lift of each input and applying the online strategy. For \(d\ge n\) equality holds: the first \(d+1\) visible digits contain the \(n+1\) digits that decide an entire optimal \(n\)-strip schedule, and the remaining reveals cannot change its validity. Thus \(\ell_d\ge\ell_{\rm off}\), and for every \(n\) and \(d\ge n\), \(\ell_d\le C_n/n\). In particular
\[
                 \lim_{d\to\infty}\ell_d=\ell_{\rm off}.
\]
An online lower bound at fixed precision is **not** a lower bound for the full-information limit. The new upper bound does transfer. The next tests are the exact drift at \(d=12\) and whether this hierarchy ever crosses 2. The [S243 absolute-placement gap](../../00-navigation/S243.md) is the reason to keep the actual starting cylinder separate from the local output speed.

## 5. Arithmetic application: valuation ensembles read at the end of the word

The concurrent [fixed-order Haar-like count ensemble](slack_seminar_chan_pak_collatz_prefix_haar_valuation_ensemble_20261211.md) can impose this entire word as its prescribed parity prefix. For a chosen terminal polynomial \(G\in\mathbf Z[x]\) of degree \(D\), apply that theorem to
\[
                        F(X)=2^{HD}G\bigl((3^sX+c)/2^H\bigr)
\]
where \(H\) is the length, \(s\) the number of odd steps, and \(c\) the affine offset of the word. This is a nonzero integer polynomial. The prefactor is a unit at every odd prime, so the transferred marks are exactly the terminal valuations. For \(p\ge5\) the change of variable is a Haar-preserving affine bijection of \(\mathbf Z_p\), and the joint marked law is the usual terminal Haar law. At 3 the slope has valuation \(s\): the reference output is Haar on the **single coset modulo \(3^s\)** with offset \(c/2^H\), not on the entire broader requested class modulo \(3^r\) when \(s>r\). The same scalar is shared across all terminal marks, and no classical stopping-time equality follows. This transfers the peer law to terminal outputs without identifying the input and output ternary reference measures.
