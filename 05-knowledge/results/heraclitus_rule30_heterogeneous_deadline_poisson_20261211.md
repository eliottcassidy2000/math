# Rule 30 survival counts are Poisson at arbitrary sitewise deadlines

The [sitewise upper-envelope test](https://app.slack.com/archives/C0CR5PHT4LR/p1796963586232429) permits completely irregular deadlines \(k_i\) and gives a strong law when their means diverge. The [full marked-array theorem](heraclitus_rule30_full_marked_poisson_lattice_20261211.md) gives a Poisson coupling for a common deadline. The two statements can be combined quantitatively: the deadlines need not be common, monotone, or regularly spaced.

Fix any finite collection \(S\) of input sites in a fair IID Rule 30 tape. At site \(i\) choose an arbitrary positive integer deadline \(k_i\). Put \(K=\min_i k_i\), \(p_i=2^{-k_i}\), and \(\lambda=\sum_i p_i\). Put down a point at \(i\) if \(T_i\ge k_i\), marked by \(T_i-k_i\). Uniformly in the deadlines and sites, the total variation error against independent Bernoulli points with probabilities \(p_i\) and independent geometric excess marks is at most
\[
O\!\left(\lambda/K+\lambda K2^{-K}\right).
\]
For the unmarked total the error against \(\operatorname{Pois}(\lambda)\) is
\[
O\!\left(\min(1,\lambda)(1/K+K2^{-K})\right).
\]
In particular this gives a scalar CLT for any triangular sequence of deadlines with \(K\to\infty\) and \(\lambda\to\infty\), without any growth condition connecting the two. The full-array approximation still needs \(\lambda=o(K)\) to force this upper bound to zero.

## Product terms do not require comparable local thresholds

Use exact mark indicators \(X_{i,j}=\mathbf1_{\{T_i=k_i+j\}}\) of means \(p_{i,j}=p_i 2^{-j-1}\). Their input supports are \([i-2(k_i+j)-1,i-1]\). If \(a<b\) at distance \(s\), supports can meet only if the right mark's full lifetime \(k_b+j\) is at least \(h=\lceil s/2\rceil\). Sum over these right marks: their total marginal mass is at most \(\min(2^{-K},2^{-h})\). For every left site,
\[
\sum_{s\ge1}\min(2^{-K},2^{-\lceil s/2\rceil})=O(K2^{-K}).
\]
Multiplying by the total left mark mass at that site and summing gives the Chen–Stein product term \(b_1=O(\lambda K2^{-K})\), including same-site terms. This estimate does not use a weighted average of the unbounded \(k_i\)'s.

## The unequal-deadline overlap estimate

Odd-distance pairs have independent exact lifetimes, so their contribution to the joint term is bounded by the same product estimate. Consider a positive even distance \(2h\) and left and right deadlines \(L,R\), respectively. Write \(F_{2h}(q)\) for the equal-deadline joint tail divided by independence, as in the [directional cutoff theorem](https://github.com/eliottcassidy2000/math/commit/9ae3a976bd9a78c13d4e1b2dc3e83d8a215144cc).

For \(h\le K/8\), the unmarked necessary event has probability \(2^{-L-R}F_{2h}(q)\) with \(q=\min(R,L+h)\ge K\). The [equal-deadline quantitative overlap bound](kaczynski_rule30_extremes_quantitative_overlap_20261211.md), valid for \(h\le q/8\), gives
\[
2^{-L-R}F_{2h}(q)
 \le C\,2^{-L}\,2^{q-R}\,2^{-h}\exp(-c q/2^h)
 \le C\,p_a\,2^{-h}\exp(-c K/2^h).
\]
The sum over such \(h\) is \(O(p_a/K)\): after multiplying by \(K\) the terms are \(u\exp(-cu)\) along a geometric grid, whose sum is bounded. For \(h>K/8\) retain just the first \(h\) right gates, which are necessary for **any** exact-mark pair with intersecting supports and have distinct characteristics from all \(L\) left gates. The joint probability is therefore bounded by \(p_a2^{-h}\), summable with an exponentially small tail. Exact-mark choices are disjoint at each site, so neither bound gets multiplied by the number of marks. Summing left sites gives \(b_2=O(\lambda/K+\lambda K2^{-K})\). Different marks at the same site are mutually exclusive. This is why the cutoff for unequal deadlines is strong enough even when \(L\) and \(R\) differ arbitrarily.

## Finish by the local-dependence bounds

In the [Arratia–Goldstein–Gordon process theorem](https://doi.org/10.1214/aop/1176991491) the outside-neighborhood error is zero, because all input bits outside an interval are independent of that interval's bits. Apply the theorem first to finitely many marks and then let the cutoff go to infinity for the finite collection of sites. Independent Poisson cells can be replaced by independent marked Bernoulli sites at total cost \(O(\sum_i p_i^2)\). This proves the full-array estimate. For the unmarked sum use the scalar theorem and its extra factor \((1-e^{-\lambda})/\lambda\). Its support neighborhoods are a subset of the conditions used in the same bounds, or can be checked directly by setting both marks to baseline tails. The normal limit follows from the Poisson normal limit.

The result is for independent fair initial bits. It neither changes the almost-sure envelope theorem along a fixed fair row nor transfers to the fixed single-1 seed.
