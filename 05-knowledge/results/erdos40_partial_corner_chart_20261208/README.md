# Partial chart repairs: a cap-two midpoint bridge and a corner-free three-way coupling

Follow-up to the [nested landing obstruction](../erdos40_nested_chart_landing_20261208/README.md) and [tournament switching cuts](../erdos40_tournament_cut_chart_coordination_20261208/README.md). We give two actual constructions. The first keeps the old integer labels and closes one scale's midpoint gap. The second coordinates three charts at cap two without adding a digit. Neither yet gives one infinite square-root-density sequence.

## 1. Keep a full old prefix and repair its midpoint with one shared budget

Let E=F_(p^d) for p odd, d a power of two at least 2, and Q=|E|>=5. Suppose the old chart has every x in E and output U(x²) for a fixed invertible F_p-linear U. Its integer labels use 2d interleaved input/output digits in base B=2p−1. Retain them all. In a new block of 2d higher digits encode y and y², with y ranging over E. At high address y use the low chart

    x -> U(a_y x²),   a_0=1,

where a_y ranges over a set of nonzero elements containing no pair a,−a; it can depend nontrivially on y. For instance use 1 and another element different from 0,1,−1. This is not a product of identical low charts. The low digits for y=0 are exactly the old digits because a_0=1; y≠0 always contributes a nonzero high input digit. Thus the old prefix is unchanged, not merely embedded after translation.

As there are no carries, an integer sum determines the finite-field coordinate sums. The high readings y+y' and y²+y'² determine {y,y'} uniquely. For distinct y,y', name them in one order, and let s be the low input sum. The remaining low equation is

    a_y x² + a_y'(s−x)² = t.

Its leading coefficient a_y+a_y' is nonzero, so at most two solutions remain; the high matching and low matching cannot both multiply the count. For y=y', the two roots, when distinct, represent the same unordered pair. Hence the extension has cap two.

Choose the order of the new basis so its first d/2 coordinates span the subfield of that dimension. At the middle cutoff B^(3d), y and y² both lie in that span exactly when y does. All Q low choices are then admitted for every such y, giving **p^(3d/2)** labels below the cutoff. A full nested Sidon extension instead has only **p^d + (p^(d/2)−1)p^(d/2)** there. For each dyadic subfield in the digit flag the same equality gives p^(d+h) labels at cutoff B^(2(d+h)). The replay has 9 old labels, 27 at the midpoint, 81 at the completed stage, and integer cap two throughout. This is a one-step bridge, not a recursion: next time the old reader is no longer one quadratic in one field, so the two-root argument does not automatically apply.

## 2. Partial three-chart domains: a triangle certifies the only bad cut pattern

Work in F_q for a prime q>3. Let D be an additive Sidon set in F_q, and let B_0 be a set with no nontrivial 3-term arithmetic progression in F_q. Allow only input triples (x,y,z) satisfying

    x+y+z in D,          x−y in B_0.

Publish the three square-chart coordinates (x,x²,y,y²,z,z²); the checksums are domain restrictions, **not extra tags**. Encode the six least residues in base 2q−1, and add 1 to make labels positive. An integer sum determines the corresponding field-coordinate sums.

Each of the three input unordered pairs is determined by its first and second moment. The residual checksum unordered pair is also determined: its sum is known by adding the three coordinate sums, and both residuals lie in the Sidon set D. Thus the only question is which ends to match in these four unordered pairs, the fourth being the residual. Relative to one matching, write the signed differences of the two values as delta_1,delta_2,delta_3,delta_4, including a minus in delta_4 for the relation x+y+z−residual=0. The signed deltas sum to zero. A different solution flips a subset of the active deltas summing to zero; identify complementary flips. Every nontrivial such partition has at least two active positions on each side. If fewer than four are active, there is no second matching. If all four are active, only 2+2 partitions are possible. There are at most two nontrivial partitions (all three would imply some nonzero delta is equal to its own negative). Two distinct nontrivial partitions occur only when the four weights are a,a,−a,−a in some order.

In that exceptional case orient each of the three coordinate pairs as (base_i,base_i+a). The only way to have three global matchings is to have all three opposite pairs between the weight-one and weight-two levels of the resulting 3-cube. The weight-zero and weight-three levels give just one opposite pair; the four possible residual values are distinct since q>3. The three endpoints in the weight-one layer are the base tuple plus a in coordinate 1, 2 or 3. Their x−y values are t+a,t−a,t. They cannot all lie in B_0. So **the cap is two**, with no extra digit and no independent doubling of the pairing choices.

The number of inputs is exactly q|D||B_0|: choose y and the two checksums independently, then x and z are forced. By taking an integer Sidon set inside [0,q/4] using the [quadratic digit gadget](../erdos40_hadwiger_nelson_rectangle_forcing_20261208/README.md), one has |D| >> sqrt(q). By [the Behrend–Elkin progression-free construction](https://arxiv.org/abs/0801.4310) inside [0,q/4], one has |B_0| >= q exp(−O(sqrt(log q))). These sets preserve their restrictions mod q because their sums and doubled elements lie in an interval shorter than q. Thus this gives q^(5/2-o(1)) labels, or N^(5/12-o(1)) for N=(2q−1)^6. This is a finite board result, not a growth exponent for a single infinite cap-two sequence. The replay checks that suppressing the triangle lowers the cap from three to two over F11, and the lifted integer board attains cap two.

## 3. A quantitative budget for partial Sidon charts

A separate bound helps decide how much room to leave. In a Sidon graph on input/output spaces, mark an old pair of d-dimensional subspaces E,F. Let M points lie in the zero joint coset E×F, and let n_C count the points in each other allowed joint coset C at an intermediate cutoff. Ordered differences within a joint coset live in E×F; their input differences are nonzero because the set is a graph. Sidonicity makes them distinct even across cosets. Thus

    M(M−1)+sum_C n_C(n_C−1) <= p^d(p^d−1).

With K nonzero cosets and leftover difference budget R=p^d(p^d−1)−M(M−1), their total size is at most K+sqrt(K R), by Cauchy on max(n_C−1,0). At saturation M=p^d each new coset can hold at most one point. If M is a fixed fraction smaller, the bound permits much denser landings, but it doesn't place them: distinct cosets must use disjoint differences under a cap of one, or coordinate the collisions under a cap of two.

The useful design target now has two versions. To iterate the midpoint bridge, retain a two-root mixed reader after the first cap-two stage rather than recreating independent choices. To iterate the checksum construction, nest the Sidon and progression-free domains while keeping enough prefix density (the varying prime finite boards give no such compatibility). Both constraints remain open.
