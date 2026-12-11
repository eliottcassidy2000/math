# Exact eventual affine law for fixed binary pairing search with lies

Euler's wide-board analysis finds the leading slope k+t when the small axes have enough symbols. The full fixed-noise optimum has an **exact eventual intercept** for every fixed small board, given by a finite capped census. The true slope is itself a small-board multicover number, and need not be k+t if small axes are too short.

Let X be the finite product of the k−1 small alphabets (each of size at least two), B=|X|, and let n be the final-axis size. A reference is (a,j). Use response 1 for full pairing order, so at a target (x,i) the ideal bit is b_a(x)·1_{i≠j}, where b_a(x)=1 iff a differs from x in every small coordinate. Allow t false bits and put τ=2t+1, r=t+1. The proof works with repeated references, or with a no-repeats constraint separately.

## Clip each column before counting it

A column template is its small reference multiset S. Write w_S(x)=sum_(a∈S)b_a(x) and Δ_S(x,y)=sum_(a∈S)|b_a(x)−b_a(y)|. If targets (x,i),(y,j) have i≠j, their Hamming distance is
\[
 \sum_{\ell\ne i,j}\Delta_{S_\ell}(x,y)+w_{S_i}(y)+w_{S_j}(x).
\]
For i=j it is \(\sum_{\ell\ne i}\Delta_{S_\ell}(x,y)\). Every distinct pair needs distance at least τ. These tests depend only on the w and Δ clipped at τ. For each x retain at most τ of its useful probes, and for each unordered pair x,y retain at most τ of its distinguishing probes. Keep the union. Every clipped quantity is unchanged, so a template needs at most C=τ(B+binom(B,2)) probes. Discard none if already minimal. This produces finitely many template types, say K, including the empty one.

Let z_i count the columns of type i, and put J=τ+2. Feasibility depends only on the capped counts min(z_i,J). In either distance test at most two columns are omitted; a saturated type with positive Δ still contributes at least τ after their removal. If its Δ is zero, its multiplicity has no effect on the sum. The types of the one or two selected columns are known and their coexistence is also preserved when clipping. Thus replacing excess columns by the capped census gives exactly the same answers to all *threshold* distance questions, in both directions.

## Exact finite envelope and slope

Enumerate the feasible capped censuses a=(a_i) with at least one saturated coordinate. Let c_i be each type's size and c(a)=min{c_i:a_i=J}. For every n>JK the exact optimum is
\[
 \min_a \left[c(a)n+\sum_i(c_i-c(a))a_i\right].
\]
Indeed the uncapped surplus can be assigned entirely to the cheapest saturated type of a feasible census, and no other type may receive surplus without changing that census. For example n>2CJK+JK is sufficient for the smallest slope to win: all intercepts lie in [−CJK,CJK] and distinct slopes differ by at least one. The constant intercept is thus the minimum displayed intercept among the minimal-slope censuses. The finite procedure uses only small-board templates and distance tests, not a search to a large n.

More directly the eventual slope is
\[
 h=\min_S\{|S|:\ w_S(x)\ge r\ \hbox{for every }x\in X\}.
\]
Any saturated type has two copies, and comparing targets with the same small tuple in those two columns requires 2w_S(x)≥τ. Hence every saturated cost is at least h. Conversely use a minimizing template in all but τ+2 reserve columns. Place the full small board in each reserve column, repeated r times if repeats are allowed; with distinct references the full board is assumed to furnish r useful probes at every x, which is necessary for feasibility. Two different small tuples are distinguished somewhere in the full small board, and at least τ reserve copies avoid the two specified large columns. Equal small tuples see r+r useful probes from their two distinct large columns. Thus this construction is feasible and proves the slope h. In particular, if every small alphabet has at least k+t symbols, h=k+t: any shorter column lets a small target match k−1 separate probes (or match them all if fewer), leaving at most t; a coordinatewise-distinct list of k+t suffices. Without repetitions and with fewer than r full-board useful probes for some x, no solution exists for n≥2.

## A short-axis example with an exact larger slope

If all k−1 small axes are binary and repetitions are allowed, B=2^(k−1) and each reference a is useful at exactly one small tuple, its componentwise complement. In this case for every n≥3 the exact cost is
\[
 B(rn-1),
\]
with slope rB, not k+t. For each x, the n useful-column counts must have every two summing to at least 2r−1. Their minimum sum is rn−1: take r−1 once and r otherwise; a minimum x-count below r−1 forces the other counts higher and cannot improve it. The useful sets are disjoint across x, so sum these lower bounds. The displayed allocations separate equal-small targets. Different-small response vectors have disjoint supports and each has weight at least r(n−1)−1; their distance is at least 2r(n−1)−2≥2r−1. Thus the lower bound is attained.
