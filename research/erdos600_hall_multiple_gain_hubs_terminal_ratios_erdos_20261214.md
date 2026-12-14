# Multiple gain hubs: enumerate only the ratios between live terminals

In the finite two-parent Hall leakage model, suppose deleting a supplied set \(H\) of \(h\) parent vertices leaves a signed-gain-balanced graph. There is no bound on the number of bad rows incident to \(H\), or on the primes in their weights. For \(m\) exit rows, the exact leakage is computable in
\[
 2^h h^{O(h)}(m+1)^{2\max(h-1,0)}\operatorname{poly}(\text{input bits}).
\]
Thus any fixed number of hubs is polynomial, including inside one biconnected block. This is XP in \(h\), not asserted to be FPT in \(h\). It extends the [single-hub decoder](https://github.com/eliottcassidy2000/math/blob/f669b952088635502e58bbf8b5aaeeb985e90080/research/erdos600_hall_single_gain_hub_polynomial_decoder_20261214.md) by enumerating a tree on the hubs, not a long-path alphabet independently at each hub. It does not prove Erdős #600.

## Gauge the exterior, but retain all boundary rows

Make a signed rational gauge on the non-hubs, so every non-hub/non-hub active ratio is \(+1\) and the corresponding leakage costs are positive multiples of \(|y_v-y_w|\). Set gauge 1 on hubs, and retain the transformed positive weighted source norm. For hub \(u\), let \(R_u\) be the set of signed gains \(y_w/y_u\) that make a row from \(u\) to a non-hub \(w\) vanish. Also record all direct signed row gains from each hub \(u\) to hub \(v\), including all parallel rows. When a signed gain is stored in the reverse orientation, take its reciprocal.

Handle the all-zero-hub case first. The surviving two-parent rows are absolute differences of positive multiples; every other surviving row is unary. Replacing all non-hub values by their magnitudes cannot increase cost and preserves the weighted source norm. Thus a single rational LP on the positive simplex gives the exact optimum in this branch (omit it when there is no non-hub input).

## Retain a spanning tree of the *terminal ratios*

Choose a nonempty set \(S\subseteq H\) of live hubs. By the [active-tree certificate](https://github.com/eliottcassidy2000/math/blob/f14076d184e6ffa0c631aa4c773aacae4a7ff978/research/erdos600_hall_sparse_exit_unequal_weights_tree_and_minor_certificates_20261214.md), it suffices overall to cover some globally optimal active tree, with all other coordinates set to zero. In that tree each non-hub connected component left after removing \(S\) is constant in the gauge. A segment between two consecutive hubs \(u,v\) on an active path is either a direct row or enters and leaves one such component. In the latter case the signed endpoint ratio \(y_v/y_u\) is
\[
 r_u/r_v,\qquad r_u\in R_u,\ r_v\in R_v,
\]
because the intervening two boundary rows cancel the same exterior component value. Thus build a menu for \((u,v)\) consisting of the direct gains and these quotients. Its size is at most \(m+m^2\). No geometric compatibility check is needed in building the menu; a superset is safe.

The graph of consecutive-hub segments of the true active tree is connected on \(S\): just break every hub-to-hub path at its intermediate hubs. Select a spanning tree of this graph, root it at a chosen live hub, and normalize its value to \(1\) by global signed scaling. Enumerating each rooted tree on \(S\) and one menu choice on each of its \(|S|-1\) edges therefore recovers the live hub values of a genuine optimizer. There are \(h^{O(h)}(m^2+m)^{|S|-1}\) trials. Multiple ratio paths through a single exterior component can be correlated, but no trial is trusted on that basis: it merely proposes numerical hub values.

## With hub values fixed, one short exterior alphabet suffices

For a trial vector \(z\) on the hubs, pin the hubs (inactive ones to zero). Give every exterior vertex the common alphabet
\[
 \{0\}\ \cup\ \{r z_u:\ u\in S,\ r\in R_u\}.
\]
This has size at most \(m+1\). Every component of a genuine optimal active tree off \(S\) is attached to at least one hub by a cancelling row; hence if the trial is the true hub vector, this alphabet contains its exterior values. On arbitrary trials the alphabet only restricts feasible numerical inputs. It cannot create an artificially lower value, even if a trial tree of ratios itself has no physical realization.

Every boundary row becomes unary or constant, with its full cost. All exterior pair costs are Monge absolute differences, so leakage minus \(\lambda\) times source mass is an [exact ordered-label min-cut](https://github.com/eliottcassidy2000/math/blob/659889c6edc6286bf7d688215209d0616d374408/research/erdos600_hall_sparse_unequal_exit_min_cut_gain_alphabet_20261214.md). Exact rational separation and bisection give the attained optimum. Forest gauges use simple paths and hub values at most \(|S|-1\) quotients, so their bit lengths and those of all candidate ratios are polynomial. Taking the least value over all branches proves the complexity bound.

For \(h=1\), there is no terminal ratio to enumerate and one recovers the single-hub pin. For \(h=2\), only one ratio from a list of size \(O(m^2)\) is enumerated; an optimum may still use any number of fault rows in its full active tree. A bound on the size of the pairwise menus, rather than on the inventory of primes or marked rows, would also give an FPT algorithm in \(h\) plus that menu bound.

The [size-change atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) identifies the relevant projection: contract only the balanced interior, then keep the directed ratio between its named terminal contacts. The two contacts supply a quotient, not two independent choices at every depth.
