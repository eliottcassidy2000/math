# Affine-flat gluing attains the critical port budget and the full integral distance

The [critical port law](https://app.slack.com/archives/C0CR5PHT4LR/p1796862594774629?thread_ts=1796855245.499679) gives the best asymptotic relation count for d-child definitions with d+1 incidence ports. The cyclic interval construction can lose the intended distance at higher fan-in. Using affine flats instead, **for any prime power d≥2** there is one integral matrix with both arity and exact distance d+1 over every field, attaining the critical leading constant. For b=d^m singleton marks it has exactly

`r = ((d+1)/d) b (m−1)`

relations/inputs and n=b+r output labels. At general b, a union of prime-power ground blocks keeps the same leading constant up to O_d(b). The auxiliary geometry uses F_d; the resulting integer matrix can be read in *any* characteristic.

## The direction tree that keeps full width

Take ground labels V=F_d^m (m≥2) with basis e₁,…,e_m. Starting from the zero subspace, build linear directions at levels j=1,…,m−1.

- The ordinary branch directions at level j are graphs of the d^j maps from span(e₁,…,e_j) to span(e_m): span(e_i+a_i e_m : 1≤i≤j), for a_i∈F_d. Forget the final a_j to find the predecessor.
- Add the vertical branch with directions span(e_m,e_i+a_i e₁ : 2≤i≤j). These contain e_m, so they never collide with ordinary graph directions. Again forget the final a_j to find the predecessor.

Thus the root has d+1 children and each subsequent direction has d children. There are (d+1)d^(j−1) directions at level j. Include as output labels all affine cosets of every direction. Each has d^j elements and splits into d disjoint cosets of its chosen predecessor, giving one unit-coefficient defining relation. There are b/d^j cosets of each direction, so each level contains exactly (d+1)b/d labels. A child coset lies in exactly one coset for each of its designated parent directions, hence is used d times (and once in its own definition). Singleton marks are used d+1 times in the first layer. No label uses more than d+1 ports.

## Uniform integral distance, including high fan-in

Use indicator columns of all labeled flats as the integer check matrix, with the singleton columns being the identity. The parent-minus-children relations lie in its kernel and form an integral basis: eliminate coefficient entries in decreasing dimension using the unique defining relation of each nonsingleton, and then the singleton coefficients must vanish. The same argument works in every field, giving an injective encoder of dimension r with output arity at most d+1.

Among at most d distinct output labels, choose one of maximal dimension j. Every other label intersects it in at most d^(j−1) sites (or no sites); maximality prevents any strictly larger flat from containing it, and equal dimension with full intersection would make the labels identical. Thus their union covers strictly fewer than d^j of its elements. Its private ground site proves linear independence over any field (or directly forbids a relation with all those coefficients nonzero). The j=0 case has disjoint singleton labels. Therefore the distance is at least d+1, while each defining relation has weight exactly d+1, giving equality.

For a general mark budget b, use the base-d expansion to partition the ground into blocks of powers of d, taking the construction independently in each nonsmall block. The weighted sum of the logs of the block sizes differs from b log_d b by O_d(b): there are at most d−1 blocks of each size, and the losses relative to the largest size form a geometric sum Σ t/d^t. Add unused singleton marks if needed. The leading constant (d+1)/d matches the logarithmic port upper bound. The separation here is in the ground-set intersections of all labels, not merely in the names or shifts of the tracks.


## Full distance in the supercritical port regime

The same trick answers the [overlap question](https://app.slack.com/archives/C0CR5PHT4LR/p1796862704540339?thread_ts=1796855245.499679) even when more than d ports are available after a definition. Fix a prime power d and p>d. Let a=ceil(log_d p), choose a fixed auxiliary a-dimensional subspace W of F_d^m, and select any p distinct offsets in W. At layer j≤m−a use directions spanned by e_i+v_i, i≤j, outside W, branching over those p offsets in every new coordinate. If singleton marks have only one available port, fix the first offset and branch from the second; any fixed positive number of first options makes the same asymptotic. Graph directions never collide, every child coset is used at most p times, and every parent splits into exactly d predecessor cosets. At level j the label count is b p^(j−1)/d^j (for the single first offset), which gives Θ_(d,p)(b^{log_d p}) relations by the final level. For b not a prime-power block size, using a largest such block suffices for the same order.

The private-site argument is unchanged: among at most d distinct labels, the largest flat still has a point not in the others. Thus the code has arity at most p+1 and distance exactly d+1 over every field. Below criticality a single layer of disjoint d-blocks also gives linear throughput at distance d+1 (when the post-definition port budget allows the stated arity; a parent requires one use, and only the singleton children need be read). So the whole port-growth phase diagram can keep its full intended distance for prime-power fan-in, not merely its relation count.
