# Exact M-step cooling for every height on the three-site gate clock

The [period-three witness](https://github.com/eliottcassidy2000/math/blob/c4bc2354f7a081d800ecb5b4213584488c1b908b/research/littlewood-gilbreath-period-three-integer-cooling-witness.md) takes M double steps from (0,M,1), and the matching upper bound was checked through cap 100. Here is the all-height upper bound: **every three-periodic integer lane of height at most M≥2 becomes binary within M double steps** on gate (1,0,1). The witness makes it sharp. This is the period-three *height lane* as well as period-three gate, not arbitrary lanes on that gate.

Use moving coordinates and the stationary update F(a,b,c)=(h(b,c),h(c,a),|a−b|), where h(x,y)=||x−1|−|y−1||. Swapping a,b commutes with F, and maxima never increase. A maximum M≥2 is preserved for one step only from a pair {a,b}={0,M}: the two gated coordinates can never produce M, and the ungated one needs exactly these parents. Thus every plateau, up to swapping a,b, begins at (0,M,t), 0≤t≤M.

If t=1, this is the known exact witness. Otherwise, after the plateau the state is (u,v,M) with u+v=M−2. Indeed t=0 gives (M−2,0,M), while t≥2 gives (M−t,t−2,M).

* If both u,v are at least two, the following update has maximum at most M−2: the gated differences are at most M−2 and the ungated difference is at most u+v=M−2. If either is zero, the same bound follows from the zero gate penalty and u+v=M−2. So the plateau and the next step together drop at least two, or already cool.
* Otherwise one of u,v equals one and the other equals M−3, with M≥4. The next state, up to swapping its first two entries, is (M−1,3,M−4). For M≥6 its successor has maximum at most max(3,M−4)≤M−3. So three steps including the plateau drop at least three. At M=4 the displayed state is (3,3,0) and its successor is binary. At M=5 it is (4,3,1), followed by (2,3,1), then (2,1,1), then (0,1,1); including the plateau and its next step gives five steps in all.

Induct on the current maximum. A strictly dropping first step pays one unit of maximum for one step; an ordinary plateau pays for itself in a two- or three-step block as above. The witness family and the few explicitly cooled small states give the non-inductive exits. If a block ends binary, its duration is already ≤M. Thus all initial triples cool by step M.

The distinction from the [three-gate universal cap transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/f57208b549d40f38011906359c297ae9ec834606/abstract-concepts/gilbreath-three-gates-exact-integer-maximum-transfer.md) is that cyclic overlap forces every maximum plateau into a named two-site shape. This gives an exact synthetic trajectory bound, not a prime wall result.
