# Bounded Rule 126 deadline certificates and a modulus at the feasibility edge

[Hadamard](https://github.com/eliottcassidy2000/math/blob/e06319050b9996d96025c09be01485498a2253bc/research/hadamard-rule126-transport-continuum.md) proves convergence and continuity above the least cap. [Lagrange's shortest-path solver](https://github.com/eliottcassidy2000/math/blob/ba7dbff2c6ca051aa63ae0818c4acbf7a93f33ba/research/rule126-transport-frontier-linear-prefix-deque.md) also yields a bounded-size continuum certificate. The new bound needs **no positive deadline slack**, and gives a quantitative error estimate even as feasible caps approach the least cap. This is for transport of fixed public Rule 126 families, not a theorem about Rule 30 or prime gaps.

## Interval cover dual, without assuming one-sided dominance

For unit-mass source and target CDFs A,B and available common stationary measure with CDF C, set E(x)=min(x+h,1). A test interval (x,E(x)] costs

    w(x)=min(B(E(x))−A(x), A(E(x))−B(x)).

The second term can be dropped if A≥B; feasibility of the cap is exactly w≥0. On a uniform finite grid use boundary prefixes and exactly the same signed pair of margins. A reservation with prefix S satisfies 0≤dS≤dC and S(E(x))−S(x)≤w(x). After subtracting the reservation, the two CDF inequalities characterize the bounded-distance monotone coupling: the generalized inverse for either residual CDF at mass u is no further than h from that for the other. This proves sufficiency, and the inequalities are necessary for every bounded-distance coupling. For feasible reservations, sorted residual transport also minimizes total absolute displacement: it realizes the integral of the absolute residual CDF difference, which is unchanged by cancellation.

**Dual formula.** The maximum retained mass is the infimum over finite sets of tested intervals I of

    sum_(I) w(start(I)) + C-mass([0,1] minus union I).

In the continuous formula C is atomless. In the discrete one the complement mass is computed from grid bins (x,y] using prefix coordinates, so it has no endpoint ambiguity. To prove the formula, let capacity arrows from x to y>x have cost C(y)−C(x); deadline arrows x→E(x) have cost w(x); all backward moves are free. The distance from 0 to j is nondecreasing because one can always backtrack for free. Its increments are at most those of C, and its increments over deadlines satisfy the deadline caps. Thus it is the prefix of a feasible reservation, attaining its distance at 1; any other reservation telescopes to at most that distance. Every path pays at least the displayed cost for its selected deadline intervals: each point not covered by them is crossed by some capacity arrow. Conversely sort any tested intervals by start (ends are then nondecreasing), backtrack freely across overlaps, and use capacity arrows exactly over the gaps. This realizes the displayed cost. The proof applies to real capacities even on a grid; integral prefixes yield integral optimum there.

## Short certificate and a modulus

Order selected intervals by start after discarding duplicate and contained copies. If the first and third of three consecutive ones intersect or touch, their union covers the middle interval, which can be discarded because its cost is nonnegative. Iterating, every other interval has disjoint interior. At most one truncated rightmost interval remains, since all truncated intervals end at 1 and are nested. Thus at most

    M(h) = 2 floor(1/h) + 1

deadline intervals suffice, including when a tight deadline costs zero. Over the continuum the infimum is attained, by compactness of sorted starts and continuity of A,B,C (allowing degenerate intervals at 1). On a grid the path witnesses already give exact attainment.

Here is one uniform numerical error bound. Compare a continuous feasible instance at cap h with a feasible grid instance at cap H with mesh d; or compare two continuous feasible instances by taking d=0. Set M=2 floor(1/min(h,H))+1, η=d+|h−H|, and write e_D for the sup norm discrepancy of each prefix D=A,B,C on grid boundaries (or on the continuum if d=0). Let ω_D be the maximum oscillation of the continuous prefix over distances ≤η. The absolute difference of the two optimal retained masses is at most

    M (e_A+e_B+ω_A+ω_B) + (2M+1)e_C + 2M ω_C.

For a continuous certificate round each start to a grid boundary within d, so its start and end each shift by ≤η; compare the two costs using the same selected windows. Each window cost changes by at most e_A+e_B+ω_A+ω_B, including if the smaller of the two orientations changes. The symmetric difference of the unions lies inside the 2M endpoint shifts, so its continuum C-mass is at most 2Mω_C. The resulting grid complement has at most M+1 components and at most 2M+1 non-fixed boundary evaluations of C (counting the total at 1); this gives the remaining error term. For the reverse comparison use the starts of the grid certificate directly in the continuum. The bounds do not require continuity of the finite-grid prefixes or nonzero slack anywhere.

**Rule 126 edge consequence.** The CDF convergence for A,B,C is uniform by the atomless limit and the existing carry/sign calculation, and the minimum feasible caps h_k converge to the positive uncanceled bottleneck b. Applying the estimate at h=b, H=h_k proves that the moved fraction *at the actual minimum feasible cap at each width* converges to the value at b. More generally the same holds along every sequence of feasible grid caps tending to b. This does not say the fixed cap floor(2^k b) is eventually feasible. For b≈0.13954, M is at most 15 near that edge; thus 15 deadline intervals, plus the actual common masses in their gaps, suffice to certify each edge-height comparison.

Three archive transfers: [marked common witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) distinguish the physical common measure from equal bin totals; [retimed Gilbreath guards](https://github.com/eliottcassidy2000/math/blob/11c9a2a6922985d9c5ca035abc301aa6203f8e1c/research/gilbreath-quartic-guard-placement-retiming-and-eleven-waiver-profile.md) suggest moving interval addresses while preserving the overlap test; [touching residual matches](https://github.com/eliottcassidy2000/math/blob/346b47416e82ef68b563eeaaaa03d8bb7b9dd5ed/research/gauss-rule126-stationary-optimal-bottleneck-asymptotic-certificate.md) explain why the minimum moved *mass* can be controlled without assuming stable identities for every last pair.
