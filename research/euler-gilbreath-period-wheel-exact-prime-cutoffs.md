# A periodic selector wheel has an exact prime cut-off in each unit class

The [64-switch construction](https://github.com/eliottcassidy2000/math/commit/401f8a6a07a52cc83f77cb8ad59c683b60165be2) bounds wheel coverage at \(p=Pn/G(u)+O_P(1)\). For pure repetition, the error can be replaced by a precomputed signed integer and the exact cutoff holds uniformly for all sufficiently large numbers of repeats. The same formula covers a terminal period with a specified handful of extra sites.

Let \(A\subset[0,P)\cap\mathbb Z\) be the named sites, \(T\subseteq A\) the terminal extras, and use offsets \(A+P\{0,\ldots,n-1\}\) plus \(T+Pn\). For \(p>P\), write \(u=-p^{-1}\pmod P\) and order the \(a_i\in A\) by \(r_i=[u a_i]_P\). Let \(r_{m+1}=r_1+P,\ a_{m+1}=a_1\), and put
\[
 G_i=r_{i+1}-r_i,\qquad
 H_i=a_{i+1}-a_i-P{\bf1}_{a_i\in T}.
\]
Then the offset set covers all residues mod \(p\) exactly when
\[
 p\le \min_i (Pn-H_i)/G_i.
\]
For each of the finitely many \(u\), put \(G=\max_iG_i\), \(H=\max_{i:G_i=G}H_i\). For all sufficiently large \(n\), the criterion is just \(p\le (Pn-H)/G\). In particular the tie at the biggest gap must be resolved using *the preceding* site's terminal bit, not the following site's bit.

To prove this, divide modulo \(p\) by \(P\). The least nonnegative start for a site \(a_i\) becomes \(s_i=(a_i+pr_i)/P\), an integer in \([0,p)\). Since \(p>P\), ordering by \(r_i\) is the exact cyclic ordering of starts. The start contributes an interval of \(n+{\bf1}_{a_i\in T}\) consecutive residues. If any interval wraps or overlaps the next one, its extra length is at most one relative to any other, so it cannot repair a gap left after the end of the *next* interval: starts are strictly ordered in integer steps and hence their last covered positions, lifted periodically, are nondecreasing. Consequently coverage is exactly the set of comparisons \(s_{i+1}-s_i\le n+{\bf1}_{a_i\in T}\), including the cyclic last one. If \(n\ge p\) the same criterion trivially holds. The gap identity \(P(s_{i+1}-s_i)=pG_i+a_{i+1}-a_i\) proves the formula. For large \(n\), any smaller \(G_i\) gives a strictly larger upper cutoff than every maximal gap, proving the reduction.

A positive dilation of the offsets preserves all residue counts at primes not dividing the dilation, and collapses the offsets to zero at primes dividing it. Thus the smallest admissibilizing dilation is *exactly* the product of the covering primes; the formula computes its primes above \(P\) by one cutoff per unit class, with the finitely many smaller primes tested directly. In the guarded template the final retained guard has a corresponding terminal site of type \(0\) in the next period. The leading exponent is unchanged by \(H\), but the cutoff predicts precisely which near-threshold prime still has to be paid. This is for the full-union wheel, not realization of actual consecutive primes.
