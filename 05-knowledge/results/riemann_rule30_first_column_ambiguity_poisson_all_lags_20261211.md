# Rule 30 first-column ambiguities are asymptotically Poisson

This closes the finite-strip gap in [Kaczynski's near-Poisson bound](https://github.com/eliottcassidy2000/math/blob/bec911fda4965732a288ac91856ce0a6466c2212/05-knowledge/results/kaczynski_rule30_ambiguity_near_poisson_finite_strip_certificate_20261211.md). It uses [Hadamard's exact ambiguity and strip transfer](https://github.com/eliottcassidy2000/math/blob/e541769c579315bc5ce7db7589aa3df94a357391/05-knowledge/results/hadamard_rule30_shield_first_column_exact_ambiguity_20261211.md), but no fixed-lag spectral enumeration. The input is iid fair.

Let A_w(r) be the event in which the extreme right ancestral bit can affect the first tested output of a w-layer Rule 30 shield. Equivalently the adjacent time column at endpoint r has B_t(r)=0 for t=0,…,w−1, where B_t(r) is the t-step output with ancestral interval [r−2t,r]. Its probability is 2^(−w). If N2^(−w) stays bounded, the process on N consecutive endpoints is within O((log w)²/w) in total variation of independent Poisson counts of intensity 2^(−w) at each site. In particular for N2^(−w)→λ the number of ambiguities tends to Poisson(λ); on the 2^w spatial scale the rare positions converge to a unit-rate Poisson process.

## Every fixed strip has a forbidden time word

Consider even separation s=2j≥2. On the joint ambiguity event the columns at r and r+s are both zero for the w observed times. Read spatially *back* from the right zero column. Write C_i(t)=B_t(r+s−i), and y(t)=C_1(t). The Rule 30 relation determines
```
C_0=0, C_1=y, C_2=y,
C_i(t)=C_(i−2)(t+1) XOR (C_(i−1)(t) OR C_(i−2)(t))  (i≥3).
```
The required lookahead of C_i is at most floor((i−1)/2), by induction. Therefore if a time block of y starts with 1 followed by j−1 zeros, at that first time all C_i for 1≤i≤s are one: the shifted term uses only zeros and the OR propagates the leading one. This contradicts C_s=0. Thus y avoids the word 10^(j−1) wherever the whole j-letter word is visible.

Counting only disjoint j-letter blocks already bounds the number of eligible y-words by 2^w(1−2^(−j))^floor(w/j). To transfer the count to strip paths, fix y. It determines the driver B_t(r−1)=C_(s+1)(t) at every t with j-step lookahead still visible. There are w−1 driver bits in Hadamard's transfer, so at most j are not determined this way. Interior initialization contributes at most 2^(s−1) choices. The exact transfer's joint count is this number of paths divided by 2^(2w+s−1); dividing by Pr(A_w(r)) gives the uniform bound
```
Pr(A_w(r+2j) | A_w(r)) ≤ 2^j (1−2^(−j))^floor(w/j).
```
Thus even those fixed lags with exponentially many surviving paths have conditional overlap tending to zero. The key witness is a forbidden pattern in the *opposite time column*, not a claim that its bits are iid under survival.

## Combine with the fresh-pivot bound at long lags

Odd separations have disjoint pivot parity, hence exact independence. At even separation 2j, the two lists of triangular gate pivots have at least w+min(j,w) distinct positions. Keep one equation at each pivot and solve in order from right to left; each constraint costs a fair bit. Consequently the same conditional overlap is at most 2^(−min(j,w)). This bound does not need the strip transfer.

Take J=floor(log₂ w−2 log₂ log₂ w−3) when w is large. For j≤J the forbidden-word bound, summed over these j, is o(w⁻²): its negative exponent floor(w/j)·2^(−j) is at least a sufficiently large constant times log w, whereas the prefactor 2^j is at most w. For overlapping even lags j>J the fresh-pivot tail is O(2^(−J))=O((log w)²/w). The odd-lag sum is O(w2^(−w)).

Finally events with endpoint separation ≥2w have disjoint input cones. The local-dependence quantities of the [Arratia–Goldstein–Gordon Chen–Stein theorem, Theorems 1–2](https://doi.org/10.1214/aop/1176991491) are b₁=O(Nw2^(−2w)), b₃=0, and b₂ bounded by a constant times N2^(−w) times the conditional overlap sum just estimated. This proves both the count and process claims; mapping the independent sparse Poisson sites to the 2^w scale gives the continuous homogeneous process on bounded intervals.

The two-column bound was independently checked against the exact strip transfer at all even separations 2 through 16 and horizon 1 through 64 (512 comparisons). This is a rare first-column event law, not a speed statement for the full adaptive shield or the single-seed center.
