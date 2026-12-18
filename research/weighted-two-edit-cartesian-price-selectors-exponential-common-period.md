# A Cartesian price-selector forest has an exponential common cost period

The [shared-selector construction](https://github.com/eliottcassidy2000/math/blob/417287e5d008b55992de2751d3aaeb00277d63bf/research/weighted-two-edit-shared-price-selectors-large-common-period.md) uses one permanent imbalance component, with log common period of order (P log P)^(2/3) on P probes. Let *both* components vary and reuse them in a Cartesian grid. A fixed paired-swap forest then has least common eventual cost period L with
```
log L ≥ (1/(2√2)−o(1)) P
```
along an explicit sequence, using only prices 1 and 2. Every selected slope is 2 and every individual period is O(P). This is a lower bound on the largest possible common period, not a universal upper bound.

## Every integer up to the grid edge divides a common clock

Take positive integers I,t with I≥1, t≥2. Install disjoint equality components
```
U_i : (i,i−1),   i=1,…,I,
V_c : (c,c+t),   c=1,…,t,
```
where each pair lists the counts on the two shores. For each component with both shores nonempty, use any bipartite spanning tree and install both reports of each edge exchange; U_1 is a lone probe. Install both base shores. The number of probes is
```
P = I² + 2t² + t.
```
In selector (i,c), price the probes of those two components at one and all other probes at two. The two base shores give a lower bound of 2k on fractional or integral cost. Equality forces the expensive probes to vanish and the multiplicities to be constant within each selected component; at exact cost the two shore masses both equal k. Thus with common weights x and y the balance relation is x=t y, and the level is k=(it+c)y. Fractionally y=1/(it+c) is an exact unit cover. Integrally the exact levels are exactly the multiples of q=it+c. Hence by the [least-period calculation](https://github.com/eliottcassidy2000/math/blob/1e6cd784ce1fc90e3d4703f1334e588ecdd0909b/research/singleton-multicover-least-period-and-semigroup-realization.md) (or its identical weighted argument on the slope-two optimum), q is the least eventual period of the cost defect for this selector.

The grid values range without gaps over t+1,…,(I+1)t. Every integer at most t has a multiple in that range, since its first multiple above t is at most 2t. Therefore the common period of the selector family is **exactly** lcm(1,…,(I+1)t). The prime number theorem in its standard Chebyshev-function form gives log lcm(1,…,H)∼H. Choose I=round(√2 t), then (I+1)t/P→1/(2√2). For I=4,t=3 there are 37 probes and 12 price choices giving periods 4 through 15; the least common period is 360,360.

## An exact dictionary for all slope-two selectors of one paired bank

More generally, take any fixed paired-swap bank with both base shores and no pins. For prices in {1,2}, a slope-two exact cost can use precisely the connected components whose prices are all one. A balanced cheap component of sizes (a,a) supplies an exact level a. A cheap opposite pair with shore sizes (l_i,r_i),(l_j,r_j), imbalances A=l_i−r_i>0 and −B=l_j−r_j<0, supplies exact level (l_i B+l_j A)/gcd(A,B). Every selector with slope 2 has at least one such balanced component or opposite pair, since its nonnegative cheap weights must balance. Its least eventual period divides each such exact level present in its cheap subbank. Conversely each individual listed level can be made the least period by selecting only the named component or pair. Consequently the common period across *all* slope-two price choices is the lcm of these listed levels. This uses rays to bound the gcd; it does not say the rays generate every integer exact cover.

For the Cartesian forest above that dictionary gives the very same period for all its slope-two price vectors, not just the chosen 12 vectors in the small example. The reuse is unlike putting each clock on its own balanced component, and also unlike the unweighted optimal-cover *counting* quasiperiod. No conclusion about RH, fixed Rule 30 phase banks, or the leading Gilbreath wall is claimed.
