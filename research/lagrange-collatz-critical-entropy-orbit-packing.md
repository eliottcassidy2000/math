# Critical-entropy packing on every nonrepeating Collatz path

Let T be the shortcut Collatz map (even x↦x/2, odd x↦(3x+1)/2), α=log_3 2, and β=H_2(α)=0.9499555271883305… . Every finite path with distinct input states, and every nonrepeating orbit, satisfies the following uniform bound, where N(Y) counts input states at most Y:
```
N(Y) = O(Y^β / sqrt(log Y)).
```
In particular the reciprocal tail over those inputs at least Y is O(Y^(β−1)/sqrt(log Y)). The reciprocal summability itself is **not new**: [Valbuena's reciprocal-sum manuscript](https://hub.valency.io/works/W_3acreef7_v1) gives uniform bounds by another packing analysis, and the rStation manuscript [Logarithmically delayed first meetings, §5](https://rstation.ai/problems/collatz/papers/180/v1#5-a-decidable-target-set-and-an-equivalent-recurrence-problem) gives the simpler fixed-window proof with exponent H_2(3/5)≈0.9709506. The refinement below keeps the threshold at the critical slope with a constant deficit instead of a constant fractional deficit, and retains the binomial square-root factor.

For Y≥2^11 let L=floor(log_2 Y). Ignore the last L inputs of a finite segment if a length-L continuation is not entirely in its input list. On an infinite nonrepeating orbit no inputs need be ignored. Call a source x≤Y good if its next L parity bits contain at most α L−3 ones. Its image after these L steps satisfies
```
T^L(x) ≤ x 3^s/2^L + ((3/2)^L−1)
       ≤ Y/27 + Y(3/4)^L < Y/8.
```
The affine remainder bound is termwise domination by the all-odd word. The images of all these good sources are distinct because their forward times are distinct and the lag is identical. Every other complete source is bad. The parity-word map is a bijection modulo 2^L (at each lift one of the two possible next bits occurs), and at most two integers in [1,Y] represent each residue. Therefore the bad count is at most twice the binomial upper tail with first index floor(α L−3)+1. Stirling's bound there gives O(2^(β L)/sqrt(L)); the rest of the tail is a bounded geometric multiple, since the ratio of adjacent coefficients is bounded away from one for large L. This is uniform in the orbit because only distinctness and a residue bijection were used.

Consequently
```
N(Y) ≤ N(Y/8) + O(Y^β / sqrt(log Y)) + L .
```
Iterate until the remaining height is bounded. The error sums by a geometric comparison (separate the later iterates below sqrt(Y) if needed). This proves the estimate. Summing the bound over dyadic shells proves the stated reciprocal tail and, more generally, convergence of the sum of x^(−s) over visited inputs for every s>β. It does not prove convergence at s=β.

## Link to the actual slope correction

For a nonrepeating orbit all states tend to infinity. The log correction D_j=sum over odd x_i with i<j of log(1+1/(3x_i)) converges to a finite D_∞ without any hypothesis on the factor language. If M_j=min_{i≥j}x_i, the same argument gives
```
o_j−αj = log_3(x_j/x_0) − D_∞/log 3
           + O(M_j^(β−1)/sqrt(log M_j)).
```
In particular an actual nonrepeating positive orbit cannot return infinitely often to a fixed bounded-above slope strip. This strengthens the debt input of [the disjunctive-language argument](https://github.com/eliottcassidy2000/each-problem/commit/fc6535dd8d1b2a13aa541dee4aad1351a40f003e) for this implication, but this part already follows from known reciprocal summability. Its exact centered seam modulus is a separate result. The formula does not imply eventual descent: an orbit with slope excess tending to +∞ is still not excluded.

Source distinction: the [literal square-edge Pell witnesses](https://github.com/eliottcassidy2000/math/commit/3dfda744db4f60b41652bf9456c68fbe9fd6737c) are fixed finite pieces of physical orbits. Their sparse occurrences neither force nor contradict this global count. Three archived readings: [S294's finite weighted observer](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session294_context_27_20261113/README.md#L6-L29) motivates keeping the exact parity addresses instead of just the average odd count; [S293's sixth-mode lift](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session293_cycle_returns_20261113/six_history/PROOF.md#L1-L27) contrasts a synthetic projective orbit with these literal finite paths; [S295's typed continuation quotient](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/session295_construction_atlas_20261113/bridges.md#L1-L25) has the analogous need to match the observer to the operation being applied.

Plasma resumed [polynomial samples L1224–1282](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/polynomial_samples.tex#L1224-L1282), choosing limits and grid tolerances in explicit order. Random [inverse duration L1021–1065](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/inverse_duration.tex#L1021-L1065) distinguishes reaching a target at a prescribed clock from reaching it for the first time. The fixed-lag injection above requires neither Brownian mixing nor a first-arrival assertion.
