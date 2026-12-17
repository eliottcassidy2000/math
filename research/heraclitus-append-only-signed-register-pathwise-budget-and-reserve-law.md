# Exact append-only budget along every signed register path

The [monotone surcharge and causal construction](https://github.com/eliottcassidy2000/abstract-structures/blob/f385e11b48001c79d05a663e9f52491b16ace3e5/research/append-only-signed-register-exact-linear-edit-surcharge.md) and [one-bit signed register](https://github.com/eliottcassidy2000/math/blob/f64fe1cca516a93aabd462301ef839599d453ce1/research/gauss-append-only-signed-triangle-edit-register.md) motivate the full pathwise question: after arbitrary returns and sign changes, how many physical pairs did the board actually need?

Start at a regular tournament of order 2k+1, k≥1, with one permanent marked vertex. At checkpoint j its deviation from regular must be d_j, with d_0=0. Require the minimum quadratic triangle deficit |d_j|(|d_j|+1)/2, and the same full signed repair read: distance d_j for d_j≥0, and −2d_j for d_j<0. Old arcs are frozen. Define the total variation V_j=Σ_(i≤j)|d_i−d_(i−1)|.

**Exact simultaneous formula.** The minimum cumulative number of appended pairs is
```
S_j = V_j + max(0, max_(0≤i≤j) [−k−V_i−2 d_i]).
```
A single causal history attains this at every checkpoint. No lookahead can improve it. For a monotone negative run d_j=−j this recovers the prior j+max(0,j−k), but not after arbitrary returns: the extra cost only increases at a new record of −V_i−2d_i. For example with k=2, four negative steps create two extra pairs; four positive steps back to zero, and four more negative steps to the same depth, create no further extra pairs.

**Lower bound.** In extending a board by s pairs the regular reference score rises by s, while the permanent mark can gain between 0 and 2s actual wins. Hence at every transition s≥|d_i−d_(i−1)|. The cumulative surplus S−V is therefore nondecreasing. In the least-deficit score profile the |d| companions all have opposite unit deviation. At a negative checkpoint the full distance 2|d| means every companion has a bad arc, pointing out from the marked vertex; a single useful companion would permit one direct flip, giving a smaller distance by the paired repair law. The mark has k+S+d wins, so k+S+d≥−d. Combining gives the displayed running maximum.

**Attainment.** At unit positive outward steps create one new charged companion with a direct repair arc. At inward steps discharge one existing companion. At unit negative outward steps charge an uncharged out-neighbor using one pair; if none exists, first insert one centered neutral pair to create just one. The two opposite old score changes use opposite orientations to the same newcomer and leave both newcomer scores centered. At a negative outward step the uncharged reserve after the ordinary pair move is k+S+2d−1 in pre-step variables, so the neutral pair is needed exactly when the running maximum increases. At all other unit transitions the running maximum stays put. For a jump of |d_i−d_(i−1)|, use monotone unit moves inside that event. The quantity −V−2d is monotone within the jump (up by one per negative step and down by three per positive one), and so no interior checkpoint forces more than the formula. Independent adjacency-level replay checked all 8191 binary prefixes through length twelve from the directed triangle; every old arc, score, companion orientation and pair count was retained.

## Exact reserve distribution in an independent-sign test model

Let the increments be independent, negative with probability q and positive with probability 1−q. This is a fixture for the register and not an independence assumption about primes. For unit steps the reserve tape before reflection is Z_t=t+2d_t, with increments −1 and +3. The total added neutral pairs E∞ are the depth of its running minimum below −k.

For 0<q<3/4, let λ be the unique root in (0,1) of
```
(1−q) λ⁴ − λ + q = 0.
```
For every integer b≥1, P(E∞≥b)=λ^(k+b), and E[E∞]=λ^(k+1)/(1−λ). Indeed λ^Z is a martingale, and the descent to −(k+b) is skip-free, so the stopped variable is bounded by λ^(−k−b). On nonhitting paths the positive drift sends the variable to zero. Bounded convergence proves the formula. For fair signs λ is the root of λ³+λ²+λ−1=0 in (0,1). For q>3/4 the neutral-pair count grows at rate 4q−3 per event almost surely by the law of large numbers and its induced running-minimum asymptotic. At q=3/4 every finite lower level is hit almost surely: in the zero-drift walk stop on first reaching −a or crossing +B, use the mean-zero bounded stopped process to bound the upper exit probability by a/(a+B), and let B increase. The expected and typical register costs here concern only artificial sign streams, not GRH or Gilbreath.
