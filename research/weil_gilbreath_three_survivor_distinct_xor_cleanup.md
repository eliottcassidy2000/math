# Exact prices for the three-survivor distinct XOR menu

The [distinct-report saturation test](https://github.com/eliottcassidy2000/math/blob/050fc7ef1aeca3a60a203dedd8de38e68f89f035/research/ramanujan_gilbreath_pooled_cleanup_erasures_and_saturation.md) asks if any bank works. For three remaining bands we can also minimize its size exactly, even when the allowed pool list is irregular, some addresses are reserved, or many available reports agree on the surviving candidates.

Let c_i be the number of usable distinct probes that isolate band i from the other two, for i=0,1,2. Complemented reports count only if physically available as separate probes; the formula does not assume that both polarities can be bought. Omit the probes constant on all three. Demand distances d_ij=r_i+r_j+s+1 for residual lie allowances r_i and s future marked erasures.

The finite-menu feasibility condition is d_ij≤c_i+c_j for each pair. If this holds, the minimum number of probes is
```
max(
   max_(i<j) d_ij,
   ceil((d_01+d_02+d_12)/2),
   max_(i, j,k the other two) [d_ij+d_ik−c_i]
).
```
This is a minimum-size result, not only a check on the total number of distinct pairs.

To prove it, let x_i count the purchased probes isolating band i. These contribute to d_ij exactly when their singleton is i or j, and a transcript with s erasures and budgets r_i and r_j forces exactly that pairwise distance. For a proposed bank size T, the inequalities x_i+x_j≥d_ij are equivalent to x_k≤T−d_ij. It is therefore sufficient and necessary that these three upper bounds, after truncation by c_k, be nonnegative and sum to at least T. Any integer T up to their sum can be distributed across the three independent types. Expanding the sum of the three minima as the minimum over its eight branch selections gives:
- the all-c branch gives T≤Σ c_i;
- the three one-(T−d) branches give d_ij≤c_i+c_j;
- the three two-(T−d) branches give T≥d_ij+d_ik−c_i;
- the all-(T−d) branch gives 2T≥Σ_(i<j)d_ij.
Nonnegativity requires T≥max d_ij. The displayed maximum is at most Σ c_i by pairwise feasibility, so it is attained.

## Original versus compressed thresholds on the five-band fixture

Suppose bands 0,2,4 survive. If we buy distinct XORs of the **four original cuts** plus an exterior dummy, the signature classes of vertices are two left-gap cuts, two right-gap cuts and the dummy. Thus (c_0,c_1,c_2)=(2,4,2) in **survivor order**. Two physical pairs may happen to induce the same report on these three candidates and still be distinct. Compress the alphabet to one representative cut per survivor gap and the caps drop to (1,1,1), a different problem.

For a realizable residual profile (2,0,0) on the three passing bands at e=4, and one future erasure, demands are (4,4,2) on pairs (01,02,12). The repeatable weighted-cycle law costs five. The original-cut distinct menu needs **six**: at most two probes isolate the leftmost survivor, so at least two each isolate the other two. Two of each works. Here the relevant profile is realized by the [facing-cut construction](https://github.com/eliottcassidy2000/math/blob/b9415a72e3ac1d907420d4959483fc027cc03983/research/gilbreath-terminal-band-all-budget-fixed-cleanup-frontier.md). This is about a single fixed batch after a supplied verdict, not a new full-guard tree or prime bound.
