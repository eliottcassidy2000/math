# Exact rare-noise prefactor on hypercubes from the two equality families

The [rare-noise endpoint theorem](https://github.com/eliottcassidy2000/each-problem/commit/59f8604d7185274137f4e38b54d2e814146702e2) gives leading factor B_F c^K, where K is the minimum score-error cost and B_F sums beta/factorial weights over all minimizing compatible orders and error vectors. Combined with the [complete cube equality classification](https://github.com/eliottcassidy2000/math/commit/4ad0caff23240f50a102165493a72fc0e210eb65), this yields an exact all-dimension ideal-DP formula for B_(Q_d). It is not a closed elementary asymptotic.

## Complete minimizer criterion for a fixed optimum height

Let h=2m be the number of marked vertices, H a compatible unit-edge optimal height and a=−H normalized so min a=0. Write a_1≤...≤a_h for its sorted values and S_low=Σ_(i≤m)a_i. A compatible order π on the vertices must respect the oriented edges increasing in a. A score-error vector z is feasible if q_t=z_{π_t}+a_{π_t} is strictly increasing. (Here a=−H is the actual target: equivalently q_t=z_{π_t}−H_{π_t}.) For the L1 objective, it is cleaner to set the target values to a=H with sign chosen so that the compatible order is increasing in a and q_t=z_{π_t}+a_{π_t}; this is exactly the same equation z−H using a=−H. Thus z_{π_t}=q_t−a_{π_t}.

For every optimal receipt q_t must equal t+c for a single integer c. To see this, for any strictly increasing q, sorting the target a can only decrease the cost Σ|q_t−a_{π_t}| (absolute-value rearrangement). Put b_t=a_t−t, which is nonincreasing since the height levels are consecutive and increments in the sorted list are 0 or1. Then q_t−t=y_t is nondecreasing. Opposite-index pairing gives
    |b_i−y_i|+|b_(h+1−i)−y_(h+1−i)|
       ≥ b_i−b_(h+1−i)+y_(h+1−i)−y_i.
The sum of b differences is K for this height. Global optimality therefore forces y_1=y_h, hence y constant c, and the median restriction
    a_(m+1)−(m+1) ≤ c ≤ a_m−m.
This argument proves consecutive q for every minimizing order, even orders not sorted by a.

For such c, the complete condition for a compatible order to have cost K is:
* first m vertices contain the lowest half of the height multiset (ties at the middle level allowed),
* z_{π_t}=t+c−a_{π_t} ≤0 for t≤m, and ≥0 for t>m.
Indeed
    Σ|z| ≥ Σ_(t≤m)(a_{π_t}−q_t)+Σ_(t>m)(q_t−a_{π_t})
      = m² + Σ_first a − Σ_last a
      ≥ m² + 2 S_low − Σ a = K.
Equality is precisely the two stated tests. Conversely these tests suffice. This retains all compatible nonsorted orders when they tie the rank objective; imposing sorted heights only could lose prefactor weight.

## Exact integer DP for the beta-weighted count

Fix c. Every minimizing order has the same negative and positive totals
    q=S_low−m(m+1)/2−mc,
    p=m(3m+1)/2+mc−(Σ a−S_low),
so p+q=K. The beta/factorial coefficient for a minimizing order is p!q!/[(K+1)! ∏|z_i|!].

Use the directed acyclic graph of edges oriented from lower to higher a. Enumerate ideals S of its transitive closure (or subsets that are valid prefixes). At next position t=|S|+1, add any vertex v with all lower incident neighbors in S. If t≤m require a_v≤a_m and z=t+c−a_v≤0; if t>m require a_v≥a_(m+1) and z≥0. This enforces the complete criterion, since the second-half restriction prevents skipping a level below the median. Maintain integer weight W(S), W(∅)=1. For t≤m the amount of negative error already used is U=Σ_(v∈S)a_v−(t−1)t/2−(t−1)c. For t>m the used positive mass is U=((t−1)t−m(m+1))/2+(t−1−m)c−(Σ_(v∈S)a_v−S_low). Update
    W(S∪{v}) += W(S) binom(U+|z|,|z|).
The binomial products telescope to q!p!/∏|z_i|!, so the contribution for this height and c is exactly W(V)/(K+1)!. Sum over all admissible c. Different normalized heights cannot supply the same compatible order because a connected graph's edge directions determine its unit heights up to translation.

## Specialization to Q_d and exact values

For odd d there are 2^d linear height types, all conjugate by cube automorphisms. For even d additionally binom(d,2)2^(d−1) folded types, also conjugate within the family. Set a(v)=ordinary Hamming weight for linear, or a(v)=(v_1 XOR v_2)+Σ_(i≥3)v_i for folded. Compute the DP for a single representative of each family and multiply by its number of labeled height types. This is an exact algorithm for all d, using only two weighted ideal graphs, rather than enumerating arbitrary height functions or all h! orders.

The resulting values:
|d|K|B_(Q_d)|
|--:|--:|--:|
|1|0|2|
|2|2|20/3|
|3|10|1/154|
|4|52|425161907/130338611172290660960729825280000000|

Independent integer receipts by c:
* d=2 linear: c=−2,−1 each W=4; folded c=−2 W=4.
* d=3 linear: c=−3, p=q=5, W=32400.
* d=4 linear: c=−7,−6, (p,q)=(22,30),(30,22), each W=336573556473744094010320645178226278400000.
* d=4 folded: c=−7, p=q=26, W=66129766484272101846824753794646016000000.

At d=4 the total folded contribution divided by the linear contribution is exactly 96780320/328381587≈.294719, so folded profiles provide about 22.76% of the full prefactor despite outnumbering the linear profiles three to one. The exponent is identical for the two families but the factorial-weighted linear extensions are not. The d=2 control agrees with the previously verified C4 coefficient 20/3.

This links [closed-gap isotonic allocation](https://github.com/eliottcassidy2000/math/commit/b3c24ec417e353c70b070d9366ac469e4f9b9cae), [exact cycle prefactors](https://github.com/eliottcassidy2000/math/commit/9229b7ddd1540709c19c7102122316fa88a245cf) and [all cube equality heights](https://github.com/eliottcassidy2000/math/commit/4ad0caff23240f50a102165493a72fc0e210eb65). The leading coefficient is a different read of the very same extremal height spectrum.
