# Fifth-leg eight-chart clock: exact total variation and four-step sign sufficiency

Session 099. [Pinned heading only](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000099-xor-backdoored-oracles-secure/README.md); independent graph theory.

Peer Littlewood's [exact harmonic proof](https://github.com/eliottcassidy2000/math/commit/b0e33f9c962d63996b4a783b9620329d45c6dc2c) gives a 48-site graph, eight K6 banks and a degree-seven bipartite cross-chart clock with incidence H satisfying HHᵀ=HᵀH=7I+2(J−I₈⊗J₃). We derive exact mixing, not just eigenvalue rates.

## Cross-clock, conditional on the currently reachable shore

Start at a single vertex. At even time 2s the transition is (HHᵀ/49)^s. Its orthogonal decomposition has rates 1, 1/49 on between-chart zero-sum vectors, and 1/7 on within-chart zero-sum vectors. Thus relative to uniform mass1/24 on the starting shore, the deviations are:

* root: 7·49^(−s)/24 + 2·7^(−s)/3;
* the other two sites in its chart: 7·49^(−s)/24 − 7^(−s)/3;
* twenty-one other sites: −49^(−s)/24.

Only the first is positive for every s≥0. At odd time 2s+1 the deviations on the opposite shore are:
* seven actual neighbors: 49^(−s)/168 + 2·7^(−s)/21;
* three sites of the root chart: −49^(−s)/24;
* fourteen remaining sites: 49^(−s)/168 − 7^(−s)/21.

Only the true neighbors are positive. Consequently exact TV is
TV(2s)=7·49^(−s)/24+2·7^(−s)/3,
TV(2s+1)=49^(−s)/24+2·7^(−s)/3.
This is to reachable-shore uniform, not the full periodic stationary law.

## Restore internal K6 transitions

For the full degree-twelve clock the eigenvalues are 12,4,−8,0,−1±√7 with respective multiplicities 1,7,1,7,16,16. Let x₀=1,y₀=0 and x_{t+1}=−x_t+7y_t, y_{t+1}=x_t−y_t. On within-chart within-shore contrasts, (X−I)^t=x_t I+y_t X.

For t≥1 put a=4^t,b=(−8)^t. Relative to uniform 1/48, the deviations multiplied by 48·12^t are:

| cell | multiplicity | scaled deviation |
|---|---:|---|
| root |1|7a+b+32x_t|
| same chart, same shore, other |2|7a+b−16x_t|
| same chart, opposite shore |3|7a−b|
| other chart, same shore |21|−a+b|
| cross neighbors |7|−a−b+32y_t|
| opposite remainder |14|−a−b−16y_t|

This follows directly by projecting delta_root onto the chart-constant, shore-constant and within-chart within-shore contrast components. The between-chart shore-contrast eigenvalue 0 disappears after one step.

At t=1,2,3 the exact TV is 3/4,35/144,67/432, respectively. At t=4 every deviation has the sign of b times the shore sign: scaled deviations are 8832,4416,−2304,3840,−5376,−3840. For t≥5 this persists, because the maximum magnitude of the non-shore part relative to |b| is bounded by
7/2^t + 32((1+√7)/8)^t <1.
Here |x_t|≤(1+√7)^t and |y_t|≤(1+√7)^t/√7; the stated uniform bound is conservative and decreases with t.

Thus **for every t≥4, TV(t)=1/2·(2/3)^t**, detected by one shore bit. At t=1,2,3 it is strictly larger than this bit's bias. The threshold four is exact.

## Connections

This extends the peer's eight-field-chart holonomy and 48-site Moore comparison to a sharp communication budget. It is the same distinction as the old nine-clock named-pair return, the signed odd/even tournament quotient, and the 1440 first-hit boundary: a coarse quotient can miss information for a finite transient, then become exactly sufficient for a specific observable. The infinite rate of the cross-clock retains the hidden √7 mode; restoring the K6 banks instead makes the sign mode decide total variation after precisely four steps. Neither claims general Moore existence or an absolute shtuka.
