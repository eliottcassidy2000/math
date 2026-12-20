# Rectangular unit-spread law and the exact first square rung

This extends [Cauchy's square unit-spread classification](https://github.com/eliottcassidy2000/math/blob/00b56b68779234d96080b0c4eb0871193726272d/research/cauchy-erdos-square-omission-unit-page-spread.md) for the shared #600/#1033 host. Nemenyi and Shannon independently obtained the same unit criterion in their concurrent [capacity](https://github.com/eliottcassidy2000/math/blob/4a0bd20247282cc4173b1c30811d05061b70965a/research/nemenyi-erdos-rectangular-omission-unit-page-spread.md) and [distance](https://github.com/eliottcassidy2000/math/blob/7155548e33f52b5c9428a8686cbb4f7fd88e9cfc/research/shannon-erdos-rectangular-omission-unit-page-spread.md) formulations. The new square-rung result is the exact spread-two versus spread-three threshold. Each of a vertices omits exactly one B neighbor and one C neighbor; the two shores have sizes b,c≥2. Let N count omitted pairs, u,v be its margins, and P count pages on each host edge. Spread is max(P)−min(P) over every cell, including zero-page edges.

## Exact unit spread

Set r=a mod b and s=a mod c.

* If r=s=0, spread at most one is always possible.
* If both r and s are nonzero, it is possible exactly when a≡±1 (mod bc).
* If exactly one is zero, transpose so r=0. Put q=floor(a/c). Then it is possible exactly when q mod b is 0 or b−1.

Constant spread zero is possible exactly when bc divides a. For example, (a,b,c)=(3,2,3) has a uniformly loaded shore but **does not** have unit spread; its minimum is two. In fact the minimum spread is always at most three on rectangular shores.

### Proof

By the [joint floor/cap balancing theorem](https://github.com/eliottcassidy2000/math/blob/e814de11eb1b231182523e45e5fa495b2bd3e431/research/heraclitus-erdos-two-sided-single-omission-joint-floor-cap.md), any feasible interval has a realization with both omission margins balanced. This also takes care of shores of size two. We have P_ij=a−u_i−v_j+N_ij, row page totals (c−1)(a−u_i), column page totals (b−1)(a−v_j). Equivalently P=(J_b−I_b)N(J_c−I_c) where J is the all-ones matrix. Hence P determines N uniquely over Q, uniform P corresponds to uniform N, and one uniform layer adds (b−1)(c−1) to every page count.

If both margins are uniform, put floor(a/(bc)) in every omission cell and fill the remainder column by column with consecutive cyclic row positions. Each column gets the prescribed same residual quota (less than b); the running pointer gives equal row sums. All omission entries differ by at most one, hence so do the pages.

With only the row margin uniform, a column quota v has its own minimal internal page interval:
[a−u−v+floor(v/b), a−u−v+ceil(v/b)].
Any actual column must extend at least that far in both directions, by its mean; all these intervals can be achieved simultaneously by the cyclic pointer construction with the individual column remainders. Both q and q+1 occur. If q mod b is 0, one interval is a point included in the other; the same holds for b−1. Otherwise two nontrivial intervals are shifted by one, forcing spread exactly two.

If both margins are mixed and P=L+Y with Y binary, the high-quota rows of Y have degree d∈{0,1}, and low-quota rows degree d+c−1; high-quota columns degree e∈{0,1}, and low-quota columns degree e+b−1. Opposite values d≠e are impossible: an empty high row meets a full low column or an empty high column meets a full low row. For d=e=0 the only possible board is the full rectangle outside one high row and one high column (so r=s=1). For d=e=1 the complement is the full rectangle outside one low row and one low column (so r=b−1,s=c−1). Let E mark that one omitted pair. In the first case N is E plus a constant matrix, since P of E is exactly Y and the transformation is invertible. In the second case N is −E plus a constant matrix. Integrality forces the constant to be an integer, and these two constructions realize exactly the announced congruences, including overlapping cases when b or c equals two. These are genuine nonnegative boards whenever the corresponding a≥0.

For spread ≤3, take t=floor(a/(bc)) and make N=t+Z with Z binary and balanced margins using the same cyclic pointer with column remainders. Each balanced margin changes by at most one across its shore and Z changes by at most one. Apply the page formula.

## Exact first mixed square rung

For b=c=n≥3 and a=n+r with 1≤r<n, the minimum is **two iff r≤2 or n≤3r**, and otherwise **three**. In particular the size-ten witness is the first size at which this rung can need three. The obstruction extends to every n≥10 by taking r=3, not only the first example.

Write H for the r quota-two rows and columns, and L for the n−r quota-one rows and columns. Let x=a−2. The page baselines before adding N are x, x−1, x−2 on LL, mixed, HH respectively. A width-two interval with upper end <x misses LL; a lower end >x demands ≥3 in each HH cell, beyond its row quota. Thus its lower end is one of x−2,x−1,x.

* For [x−2,x], LL must be empty. Its n−r low rows spend their entire quotas in high columns, whose combined quota is 2r. This is sufficient: send each low row's one omission to a high column, at most two per column; transpose these choices into the mixed block and fill each remaining high quota by its diagonal. Thus n≤3r exactly.
* For [x−1,x+1], every HH entry must be at least one, forcing r≤2. This is sufficient by filling HH with ones, adding 2−r to each high diagonal, and putting one on each low diagonal.
* For [x,x+2], HH needs two per cell, forcing r≤1, already covered by the previous construction.

Cauchy's unit law excludes spread below two on this rung. The optimum is therefore as stated.

## Recheck and transfer

A replay checked 10,816 (a,b,c) triples with 2≤b,c≤14 and 0≤a<bc. For each interval width through three, it checked balanced cell bounds, individual row and column lower sums, and the nine prefix cuts of the joint-cap theorem. Every case matched the unit law, the universal upper bound, and the first-square-rung formula whenever applicable. The formulas above are proved independently of that replay.

The archived [reference-aware tournament matrix dictionary](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3) motivates keeping the two shores distinct: here the decisive distinctions are two uniform margins, one uniform margin, or none. The exact invertible dictionary is the complement-incidence tensor above; the older comparison is an analogy, not a proof of the resulting capacity or either Erdős problem.
