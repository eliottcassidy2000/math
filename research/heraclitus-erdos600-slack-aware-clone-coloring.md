# Erdős 600: use the unused book capacity before making conflicts

For the book cap in [Erdős 600](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/600.lean), extend the [Ore-balanced clone batch](https://github.com/eliottcassidy2000/math/blob/e8f5bdc8f523c4e2600d3e505ce29474cc4d8ca4/research/heraclitus-erdos600-ore-balanced-batches-and-edge-rebate.md) and the [full page-conflict method](https://github.com/eliottcassidy2000/math/blob/4f3794a7415f4947df7cc1e345cf9b883d971562/research/weil-erdos600-equal-clone-batches-all-residue-classes.md). This is a finite extension at different orders, not a solution of the same-order gap.

For an original edge e with page set W_e of size w_e, doubling selected vertices changes its book size to w_e+|W_e∩S|. For the step from cap b to b+1, the *exact* constraint is |W_e∩S|≤r_e=b+1−w_e. This allows several clones on an unsaturated book so long as the available room is not exceeded.

## Slack-aware pair surrogate

Partition each W_e into min(r_e,w_e) classes, and put a conflict only on pairs in the *same* class of some book. Any independent set is legal, since it hits at most one from each class. Conversely each legal S has at least one such choice of partitions for which it is independent: place its selected pages in different classes, then distribute the other pages. The latter direction allows partitions to depend on S; it does not claim that a single preset graph tests all legal choices.

Balanced classes give the pointwise degree bound
```
d_conf(v) ≤ sum_(e : v∈W_e) (ceil(w_e/r_e)−1).
```
This is no larger than the ordinary page-conflict sum and is zero inside every book with 2w_e≤b+1. More generally, for a step to any higher cap B replace r_e by B−w_e. One can now use the minimum of the maximum-degree-plus-one budget and the [Ore equitable-coloring budget](https://doi.org/10.1016/j.jctb.2007.07.003) of this smaller graph. If that budget is R and kR≤n, choose size-biased color classes and a uniform k-subset inside the selected class. The mean degree gain remains 2km/n, and the exact expected internal-edge rebate is unchanged in form. All old graph edges remain.

In particular at old cap 3, books of size 1 or 2 impose no clone restriction at all. Checking only saturated books is then exact; at cap 4, size-3 books impose a triple restriction, so ignoring them is not exact. This locates the first cap where the warning about *all* books becomes load-bearing, and replaces a full triangle of pair conflicts with just one pair for each size-3 book when a preset balance is preferred.

## A concrete local capacity gap

Take a disjoint union of h copies of K5, treated as an input under cap 4 and requesting output cap 5. Every old page set has size 3 and allows 2 clones. In one copy every three-vertex subset is a page set, so selecting at most two vertices per copy is necessary and sufficient. The full pair conflict allows only one per copy. Selecting a uniformly random two per copy supplies balanced marginals 2/5 and exactly 9h new edges, including the h within-selected-set edge rebates. This illustrates a strict difference between the two clone models. It does not say this input is extremal for cap 4.
