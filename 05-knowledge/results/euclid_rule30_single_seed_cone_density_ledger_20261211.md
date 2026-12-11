# A three-fifths bound for the actual single-seed Rule 30 cone

11 December 2026. [Riemann's torus ledger](https://github.com/eliottcassidy2000/math/blob/44d8b2969ae9b7973449702c731a33481f381ae8/05-knowledge/results/riemann_rule30_torus_three_fifths_density_defect_20261211.md) and [the zero-run transfer](https://github.com/eliottcassidy2000/math/blob/ee79bcbd1bfd7c1b3dff3c7befea9b968d3f79a6/05-knowledge/results/euclid_rule30_torus_run_transfer_density_stability_20261211.md) have a boundary-corrected form on the *physical* single-seed cone. No periodicity is assumed.

At time t let w_t be the number of ones in its full active interval: width 2t+1, with a one at each edge. Let S_t count internal zero runs of length one and E_t count the zeros past the second in each long internal zero run. Put W_T=sum_(0<=t<T) w_t and D_T=sum_(0<=t<T)(S_t+3E_t). Then

    3T² - 5W_T = D_T - 6T + 2(w_T - 1).

In particular

    W_T <= floor((3T² + 6T + 2 - 2w_T)/5).
    limsup W_T/T² <= 3/5.

This is an integrated cone bound, not the observed density limit of one half and not a center-column result.

## Exact boundary term

Use a ring wide enough to hold the active intervals with at least three untouched exterior zeros through time T. Reflection/shear does not change the weight or run multisets. The cyclic row then contains exactly one extra zero run: the exterior gap. In the cyclic count w_(t+1)=r+2h (r zero runs, h of them of length at least two), this extra run contributes three. If the counts on internal runs alone are r_t and h_t, then w_(t+1)=r_t+2h_t+3. Their total length is r_t+h_t+E_t=2t+1−w_t. Subtracting twice the next weight from three times that length yields S_t+3E_t−6. Summing over time telescopes and gives the identity, including the exact final-row term.

## Stability in the cone

Call a site irregular if it lies in an internal zero run not of length two or a one run not of length three. Let B_T count them over rows 0 through T−1. The exterior run affects the torus argument only by a boundary term:

    B_T <= 6 S + 8 E + T + 2S_T + 4E_T <= 6D_T+9T+4,

where S and E are summed through row T−1. Indeed irregular zero sites cost at most S+3E. By run transfer the number of singleton one runs is at most S+E+T: the exterior run adds exactly one to the count of old long-zero runs at each tick, and the increase in zero-run count from initial to final is nonnegative. One runs of length two contribute at most 2(S+S') sites, where S' is the singleton-zero sum through rows 1 to T; the emitted singleton runs are necessarily internal because the exterior run stays at least three. Longer one runs account for at most 4E' sites by their contributions to next-row excess, also internal (their emitted core lies within the wider interval). Since S_0=E_0=0, this gives the first bound. Finally 2S_T+4E_T<=4(2T+1).

If W_T/T² approaches 3/5 along a subsequence, D_T=o(T²) and the irregular sites are o(T²). For any fixed spacetime window, a uniform sample in the cone then sees the five-site 11100 wave with probability tending to one. Discard an O(T)-size boundary strip and use the fixed backward dependence interval; an interval with no irregular sites matches a wave phase and forces the rest of the window. This describes a *necessary* local shape at saturation, not a claim that the physical seed saturates.

## Literal check

A direct row update through T=4096 verified the identity at every prefix. At T=4096 it gives W_T=8,402,067, D_T=8,337,713, w_T=4,089 (observed integrated density about 0.500802). The recurrence used was next[j]=row[j-2] XOR (row[j-1] OR row[j]), with out-of-range bits zero and the next active array enlarged by two. Counts are for full active intervals, not one half or a periodic rim.
