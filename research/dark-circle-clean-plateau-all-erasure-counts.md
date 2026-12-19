# The clean-erasure plateau has no upper erasure threshold

For every integer t≥300 and every e≥t+2, the exact worst clean simultaneous finishing cost is **e(t+1)** in a sufficiently large high-girth, cyclically highly connected, degree-(t+1) first bank. All erased matchings attain it. This removes the fixed-multiple restriction from [Euler's quadratic-range theorem](https://github.com/eliottcassidy2000/math/blob/cf6ab0129051345dc8419e6c4d330ce7d65788dd/research/dark-circle-clean-plateau-beyond-full-quadratic.md). The two improvements are to charge each private branch to *actual shared erased incidences*, and to use the binomial entropy of small supports rather than counting ordered lists of labels. It remains an existential theorem for clean surviving reports.

Earlier results cover e≤t²−t, and erased matching attainment for all e≥t+2 follows from the [balanced construction](./dark-circle-clean-erasures-bipartite-plateau.md). Take e>t²−t. As before the bank order and girth may be arbitrarily large as functions of the prescribed t,e: take girth greater than e and twice the largest possible smaller forest shore, and ensure cuts of size ≤t+e have a smaller forest shore. Let R be the maximum plausible smaller shore size, at most (t+e−2)/(t−1), and U the varying labels. Write V for all erased endpoints (each has a singleton candidate), a_v for erased degree, and j=2e−|V|=Σ_{v∈V}(a_v−1).

## Charge private branches to incidence excess

For each varying nonendpoint x, Euler's live-branch construction supplies a nonempty connected tree Q_x with precisely one live boundary edge, going to x. Indeed removing x from its component of a candidate's live forest splits that component into l branches. Each branch has at least one boundary edge and their boundary sum is at most 2l−1, forcing a unique-exit branch even if its interior contains other nonendpoints.

Take Euler's maximal-piece collection: in live components of size greater than 2R, maximal branch sides are nested or disjoint, so the maximal ones are disjoint. This follows by cutting their unique bridges: two intersecting nonnested sides have union the entire connected component, which is impossible by size. In components of size at most 2R, take the whole component if it contains a branch. It is a tree by girth. We obtain disjoint nonempty tree pieces of live boundary at most one, covering every Q_x. Every x is either inside a piece or its unique outside exit. If q is total piece size, there are thus at most 2q varying nonendpoints.

The sum of erased degrees over the pieces is at least (t−1)q: a tree piece of size b and boundary B≤1 has total live degree 2(b−1)+B. The sum of **excess** erased degrees over its marked sites is consequently at least (t−2)b, since subtracting one per erased endpoint uses at most b. Summing over the disjoint pieces gives j≥(t−2)q, not just a bound by total e. Therefore |U|≤2e−j+2q≤2e, without any comparison of e to R² or t². Also |U|≥|V|≥e+1, since the erased edges form a forest.

## Realize the common degree and sum over unordered supports

As in previous proofs, assign fresh degree t+a_v to each v∈U and add one incidence if needed for even sum D. The maximum is Δ≤2t+2 and D≥t(e+1). The Erdős–Gallai and degree-preserving switching argument [from the quarter-quadratic proof](./dark-circle-clean-plateau-exact-degree-quarter-quadratic.md) gives realizations avoiding every first-bank edge. Choose one uniformly. In the resulting combined live-and-fresh bank all varying sites have degree at least 2t+1. A difference of size h≤2t+1 automatically has cut at least 2t+1 by the simple-graph cut bound. Only 2t+2≤h≤2R need additional work.

For such an h set k=(t−1)h. As h≤2R≤3e/(t−1), k≤3e. Conditional on a set J of at most k prescribed fresh reads, another fresh edge xy occurs with probability at most 10t/e. For the double count, from a realization containing xy remove it with a directed edge uv not in J, switching to xu,yv, with both new edges absent and not forbidden. Endpoint and neighborhood exclusions cost at most 2(2+Δ+(t+1))Δ, and excluding J costs at most 6e orientations. Their sum is smaller than D/2 for e>t²−t, t≥300. A realization without xy has at most Δ² inverse choices; therefore the conditional probability is at most 2Δ²/D≤10t/e. This also applies when the conditioning graph has no realization containing xy.

If a fixed h-set has at least k internal fresh edges, union over its k-subsets of pairs. The conditional bound and binomial estimate give probability at most (16h/e)^k (or zero if k exceeds the possible pairs). Now use **binom(|U|,h)≤(6e/h)^h**, not (2e)^h. The failure probability at size h is bounded by
```
[(6e/h)(16h/e)^(t−1)]^h
  ≤ [96·(48/(t−1))^(t−2)]^h
  < 2^(−h).
```
Here the dependence on e cancels, since h/e≤3/(t−1). Summing over h≥2t+2 gives less than one, even with no upper bound on e. Fix a realization with fewer than (t−1)h fresh internal edges in every such h-set. Girth gives at most h−1 live internal first-bank edges, so the joint cut is at least h(2t+1)−2(th−2)=h+4>2t. Thus every candidate difference has joint cut at least 2t+1.

Finally the XOR of two live cuts is the live cut of their difference. A joint cut of at least 2t+1 makes the fresh Hamming distance greater than the sum of their two residual allowances, as in [the joint-bank decoder](./dark-circle-clean-erasure-private-neighbor-half-quadratic.md). The fresh bank uses ceil((t|U|+2e)/2)≤e(t+1) reads. The matching lower bound remains sharp.

## Archive connections

- [Integer Smith-lattice tools](../04-computation/experiments/s91_f1_local_densities_20261110/g20_local/lattice_tools.py) preserve the basis and the elementary divisors separately. Here the degree-sequence realization likewise preserves a specified integral incidence register while changing actual edges.
- [Signed Sierpiński guards](./sierpinski-78557-172-signed-guards.md) avoid double-charging primes by making the guards disjoint. The maximal branch pieces do the analogous no-double-charge job for the incidence excess.
- [The round/self-converse Burnside reflection](../07-reflections/lrc-dual-burnside-orbit-round-fix-self-converse-s565.md) distinguishes different counting objects. The crucial change here is literal, not Burnside: count unlabelled-order supports as subsets rather than ordered tuples, yielding the factor h in the entropy denominator.
