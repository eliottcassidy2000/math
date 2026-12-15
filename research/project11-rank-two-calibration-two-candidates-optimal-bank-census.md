# Two neighboring integers determine the entire rank-two fixed curve

The [rank-two fixed omission formula](https://github.com/eliottcassidy2000/math/blob/c758a33d56e7b3b6bcfad53b2367c478c3a7a2b4/research/project11-polynomial-calibration-rank-two-all-fixed-distances.md) scans up to H capacities. In retained coordinates it is a weighted integer-rectangle problem, and only **two candidate integers** are needed. The same transformation classifies and counts every optimal labeled bank, including its phase choices.

Let q+1 be the number of projective labels, r≥1 the nuisance degree cutoff, h the number of available phases per label, H=h−r>0 the useful capacity, and 1≤D≤qH the target distance. Set
```
T_min = ceil(D/H),     T_max = q,
x = clamp( sqrt(D/r), T_min, T_max ),
B = min_{t in {floor(x),ceil(x)}} [r t + ceil(D/t)].
```
Then the exact fixed price is **D+r+B**. The positive square root only locates candidates; use exact integer arithmetic or compare r t² with D in implementation. There is no numerical approximation in the cost.

## Proof and exact tie interval

Let k be the largest retained effective weight and m the number of labels kept. Since a rank-two departure misses exactly one projective label, the distance condition requires total retained weight W≥D+k. If t=m−1, the remaining labels can carry at most t k, so tk≥D. Thus the cost is at least D+k+r(t+1). Conversely for any such rectangle 1≤k≤H,1≤t≤q with tk≥D, set k'=ceil(D/t)≤k. Optimizing k+r t over rectangles takes k=k'. At a minimizing t we must have ceil(D/k)=t: if it were strictly smaller, one could reduce the height and strictly improve the price because r>0. Thus D can be spread as positive weights≤k over exactly those t other labels. The optimal cost is D+r plus the minimum of ceil(D/t)+r t on the integer interval. Since ceil(D/t)+r t=ceil(D/t+r t) and the unrounded function decreases up to sqrt(D/r) and increases afterwards, the two candidates suffice.

All optimal heights are precisely the integer t in the feasible interval satisfying
```
r t² − B t + D ≤ 0.
```
Indeed this is equivalent to the unrounded cost ≤B, while any integer in the interval with rounded cost below B contradicts its definition. So ties form one integer interval cut out by explicit quadratic roots. For each such t the pivot width is k=ceil(D/t). If an ostensibly optimal bank kept extra effective weight or extra noninformative partial phases, deleting them down to the lower-bound cost would improve it. Every actual optimum therefore has total D+k and support size t+1 at one of these (t,k).

## Count every physically distinct optimum

For an optimal (t,k), let R=t k−D, so 0≤R<k. Choose the t+1 retained labels. Their deficits relative to k are nonnegative integers summing to R, and at least one deficit must be zero (so the actual maximum is k). Since R<k, every weight is positive without additional clipping. The number of optimal labeled **effective-weight** profiles at that height is
```
binom(q+1,t+1) [ binom(R+t,t) − binom(R−1,t) ],
```
taking a binomial coefficient with negative top or top below t as zero. Different optimal heights have different support sizes, so their counts add without overlap. For actual phase banks substitute the coefficient
```
binom(q+1,t+1) [z^R] (G_k(z)^(t+1) − (G_k(z)−G_k(0))^(t+1)),
G_k(z) = sum_{a=0}^{k−1} binom(h,r+k−a) z^a .
```
The binomial factor chooses which named phases to keep at each retained label. The subtraction excludes the profiles whose maximum is below k; it also avoids double counting when several labels attain k. For q=5,r=1,h=5,D=5, the minimizing heights are 2 and 3, paired with widths 3 and 2. At height 2 the effective count is 60; at height 3 it is also 60; each height costs 11 queries. This uses h=5 valid named phases over F₅.

## At the shortest phase allowance the entire mixed-fault adaptive curve agrees

When h=r+1, each completed label supplies one slope and a partial label supplies no separating distance. For e wrong replies and s erasures the exact adaptive cost in rank two is
```
(r+1)(2+2e+s),     feasible iff 2e+s ≤ q−1.
```
For the upper bound use 2+2e+s distinct labels, all their phases; view an erased block as one erased apparent slope. Distinct projective directions form a distance-(n−1) rank-two linear code, so this handles e wrong slopes and s erasures. If the right-hand side needs more labels than q+1, the full-bank distance q rules out all strategies.

For the adaptive lower bound simulate a label-level scalar observer. At the first r queried phases of a label answer zero. On its last phase, the raw honest value is the slope multiplied by the nonzero product of the differences from those first r phases. This follows by choosing the degree-r polynomial with the given slope and those r prescribed zeros. Thus a single scalar error or erasure at a simulated label can be implemented using just its last physical read; incomplete labels are matched by nuisance interpolation. At the label level, erase the first s completed labels, give one genuine answer, and choose a nonzero departure annihilating that one direction. Split the next 2e replies between genuine and departure. Both hypotheses still fit and another completed label is required. Each of those 2+2e+s completions cost r+1 raw queries, even on an adaptive branch. This comparison needs neither a known intercept nor repetition of any phase.

Archive parallels: the [Ferrers Fourier rectangle](https://github.com/eliottcassidy2000/math/commit/3745092eb04bf781d5d15958d6ffb0af43e85586) separates a rectangular feasibility constraint from its boundary cost; [near-optimal Ferrers shields](https://github.com/eliottcassidy2000/math/commit/36c77faf33c116003627d3108bbc8c2e429779fc) distinguish the optimal value from its full family of shapes; [distinct Catalan subset budgets](https://github.com/eliottcassidy2000/math/commit/27506dcf6700844a27f2546d7b1b1e872c9dd8ff) similarly count ties without choosing a preferred pivot.
