# Nonzero signed circulation has an exact quadratic winding clock

[Euler's zero-total signed toll](https://app.slack.com/archives/C0CR5PHT4LR/p1796857805566269?thread_ts=1796855245.499679) makes extra laps free for the signed energy. For nonzero period sum \(V\), whole laps instead give a convex resource-allocation problem, with a different exact schedule from the physical bandwidth clock.

Fix \(R\) starting and ending tokens and mark a cut. For a pairing \(\pi\) set \(d_i=U(b_{\pi(i)})-U(a_i)\) in the cut-open coordinates; then \(D=\sum_i d_i\) is independent of \(\pi\). Assign integer wraps \(\ell_i\ge\delta_i=\mathbf1_{\{b_{\pi(i)}<a_i\}}\) with total \(Q\), the prescribed quota at the seam. The signed energy is
\[
 \sum_i(d_i+V\ell_i)^2 .
\]
As in the zero-total case the shortest routes fix edge quota differences, and additional wraps contribute one to each edge. The following is about the route/energy optimum, not the deadline under a finite bandwidth.

## Fixed-pairing exact selector

Start at \(\ell_i=\delta_i\). Each extra wrap at token \(i\) costs the next marginal
\[
 2V(d_i+V\ell_i)+V^2 .
\]
Each token's marginal sequence increases by \(2V^2>0\), even if \(V<0\). The optimum is therefore obtained by choosing the smallest remaining marginal at each step. Equivalently merge these arithmetic progressions; no search over vectors of wrap allocations is needed for a fixed pairing.

## Eventual exact clock, even after optimizing over pairings

Put \(\beta_i=d_i/V\) and \(\mu=(Q+D/V)/R\). Ignoring the lower bounds for a moment, minimize \(\sum_i(\ell_i+\beta_i-\mu)^2\) over integer \(\ell_i\) summing to \(Q\). Round the values \(\mu-\beta_i\) down, then round up exactly the required number with largest fractional parts. This is the least squared-error projection: an exchange moves any optimum to this floor/ceiling set, and the increment in error for rounding up is \(1-2\{\mu-\beta_i\}\).

In particular every rounded coordinate is at least \(\mu-\beta_i-1\). Thus whenever
\[
 \mu\ \ge\ 1+\max_{a,b}\bigl((U(b)-U(a))/V+\mathbf1_{b<a}\bigr)
\]
the lower constraints are inactive for **every** pairing. Thereafter increasing \(Q\) by \(R\) increases all unconstrained optimal wraps by one, leaving the fractional rounding problem unchanged. Since the additive increment is independent of the pairing, the globally least energy \(E(Q)\) satisfies the exact identity
\[
 E(Q+R)=E(Q)+2V(D+VQ)+RV^2 .
\]
Accordingly \(E(Q)-(D+VQ)^2/R\) is eventually \(R\)-periodic and nonnegative. It is at most \(RV^2/4\): the fractional-part vector lies in the convex hull of zero/one round-up vectors of the required total, so randomized rounding with those marginals has mean residual \(V^2\sum_i f_i(1-f_i)\le RV^2/4\); some deterministic rounding does no worse. This upper bound is valid for each pairing individually.

Both the physical and signed clocks have a finite marked state, but the physical deadline is eventually affine in laps while the nonzero signed energy is quadratic plus a periodic rounding defect.
