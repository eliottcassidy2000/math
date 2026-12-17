# An even toll pays for one Pascal atom, not two

Refine [Lagrange's three-view shared toll budget](https://github.com/eliottcassidy2000/math/blob/7b3e7157ffdf1088b818a2dfc3f1e16074795760/research/gilbreath-prime2-three-view-shared-toll-budget.md). An odd toll that starts an odd run and immediately turns makes its first corner cancel its entrance atom. If a positive even toll is charged for two adjacent corners, their sum is a **single** ordinary Pascal atom. Therefore on the same prime-2 collar, at most **736 ordinary atoms** are needed for all nonfree terms after the stride cut. With the shared four-rank price this leaves **15,480** free rank at the cut 33,554,431, forcing **3,870** surviving ternary endpoints or **1,935** free alternating clusters. A second application forces at least one free turn strictly after age **118,079,487**. All are necessary under the same actual-prime anchor and published finite gap cap, not an arithmetic exclusion.

## Match each charge to its exact polynomial

Use [the moving Pascal basis](https://github.com/eliottcassidy2000/math/blob/93188ee4010cd530ac07b53c7f5c854cad6ee2f9/research/gilbreath-prime2-turning-route-pascal-tariff-and-free-corners.md). Let [L_m,R_m] be the growing interval at age m, and write b(c,j)=binom(i+c,j) over F₂ for a polynomial evaluated at source position i. For an odd run of marked steps a,…,b (clipped at the cut if needed), its entrance atom is b(−L_a−1,a−1). For a right step this follows directly from telescoping; for a left step reflect the entrance atom binom(R_a−i−1,a−1) using R_a−L_a=a. The atom at an internal turn between steps m and m+1 is b(−L_m−1,m−1) by [turn cancellation](https://github.com/eliottcassidy2000/math/blob/2751085811834ad3d46eb107cf9738a0c8a1f2b2/research/gilbreath-prime2-pascal-turn-cancellation-deep-terminal-collar.md). In particular, when an odd entering toll produces an active turn at m=a, that atom and the entrance atom are identical and cancel. An odd toll cannot otherwise affect an active turn: as the second toll it toggles an odd height away from odd. Discard the paired terms, not any free marker.

Assign every remaining nonfree active turn to one of its adjacent positive even tolls. Each toll can receive at most two charges; when it receives both, these are consecutive turn ages. The corresponding degrees are j,j+1 and the shifts are c,c+ε with ε∈{0,1}, since the left endpoint moves by zero or one. The two identities
```
b(c,j) + b(c,j+1)   = b(c+1,j+1),
b(c,j) + b(c+1,j+1) = b(c,j+1)
```
are just Pascal. They hold on the physical sites before any of the three views, projections, or filters. The pairing is unambiguous after assigning each turn once, even when two neighboring even tolls could both have paid for one turn.

There is a further route-specific discount: if an entire retained odd run is straight and its length is a power 2^r, its sum is one atom rather than two. In the unreflected coordinate sum binom(y,j) for a≤j≤b, where b−a+1=2^r, and use Vandermonde with 2^r−1 (all its binomial coefficients are odd) to get binom(y+2^r−1,b). Apply reflection afterwards if needed.

Thus if R is the number of retained odd runs, E the number of positive even tolls, C the number of canceled entrances, and U the number of straight power-of-two runs, the ordinary contribution uses at most 2R+E−C−U atoms. Those discounts are disjoint. With F odd tolls and total loss L≤735 we have R≤floor(F/2)+1 and E≤floor((L−F)/2), by integer toll sizes. Hence the uniform charge is
```
2 floor(F/2) + 2 + floor((735−F)/2) ≤ 736.
```
For the clipped route count F and L on the retained steps, including the first retained incoming toll; allowing it only weakens the estimates. Before projection, direct exact replay of binary choices of growth direction and tolls 0,1,2,3 verified the composed polynomial at 245,584 source sites (complete through length five, sampled lengths six and seven).

## Two depth cuts and the carry-jump companion

Each remaining ordinary atom pays at most four ranks jointly across the three physical views by Lagrange's table. With width P=8192 and stride Q=16384, subtracting the same boundary losses at any K≤P gives a free rank lower bound
```
3(P−K) − 8 − 4·736.
```
At K=2048 this is 15480. A consolidated ternary endpoint pays at most four, and a free cluster supplies at most two surviving endpoints. The inequalities in the introduction follow. At K=7207 the bound remains 3 and the high-degree cut is QK−1=118079487. This cut is within the same terminal collar since [the physical stride proof](https://github.com/eliottcassidy2000/math/blob/728fe3154dc71eea9aa8d7c46c57c4ca4dc9076f/research/gilbreath-prime2-stride-doubles-terminal-corner-depth-cut.md) gives minimum collar length 134201344. For the same reason, applying the [ordinary free-corner address screen](gilbreath-prime2-dyadic-carry-jump-lookback-rank.md) at K=2048 yields N+1+J−C_jump≥5160 (three ranks per address direction). This C_jump counts paid-back origin jumps, not canceled run entrances.

## Three older proof moves

- [Physical seven-pole closure and the deficiency-three boundary](https://github.com/eliottcassidy2000/math/blob/e9b72077269fd81d6972a158a510d145484bd1e6/05-knowledge/results/deficiency_three_20261020/boundary.md): a labeled singleton and actual matching parity must be kept until closure. Here retaining the incoming location makes the entrance and corner literally equal, rather than merely equal in rank.
- [Berggren ternary boundary digits](https://github.com/eliottcassidy2000/math/blob/e9b72077269fd81d6972a158a510d145484bd1e6/05-knowledge/results/pythagorean_counts_natural_boundary_20261019/TERNARY_COUNTS_NATURAL_BOUNDARY.md): first differences reduce a full counting renewal to a boundary digit difference. Here a powered straight run has an exact boundary identity and can be charged once.
- [Rooted tournament source/sink split](https://github.com/eliottcassidy2000/math/blob/e9b72077269fd81d6972a158a510d145484bd1e6/04-computation/tournament_root_split_source_sink_census_thm4177.cpp): keep start and end packets separate before combining counts. Here the orientation-specific endpoints are retained until reflection; the entrance cancels, the exit does not.

The next arithmetic target is to bound genuinely late free turns of odd integer height, not to improve the price of arbitrary parity words.
