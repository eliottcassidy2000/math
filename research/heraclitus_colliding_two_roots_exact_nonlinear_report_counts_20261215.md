# Two colliding marked roots: exact nonlinear images and fibers at every depth

[Starting point](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7b8a55f60da8bc1ff399431358d1823bbc98a3ec/notes/colliding-marked-factors-exact-nonlinear-coefficient-lattice.md): above the pairwise separation, the marked factor box has an exact linear image. At the cutoff an example gives 16 rather than 32 reports. Here is a closed count and individual fiber law for *all* precisions at and below the cutoff for two linear factors. The law does not depend on the ramification index or on residue characteristic at fixed residue cardinality.

Let R be a DVR, π a uniformizer, and q its residue cardinality. Two marked roots a,b are each allowed to vary by π^t R. Suppose v(a−b)≥t, so their allowed balls coincide. We count their monic quadratic polynomials mod π^n. Translate by a. The coefficients are equivalent to
$$
s=u+v\pmod{\pi^{n-t}},\qquad z=uv\pmod{\pi^{n-2t}},
$$
where the two roots are π^t u, π^t v. If n≤t there is one report, and for t<n≤2t there are q^(n−t) reports (only the sum is visible). For n>2t put k=n−2t and h=ceil(k/2). The exact number is q^t times
$$
 T_q(k)=q^k+\frac{q-1}{2q}\sum_{d=0}^{h-1}q^{2k-2d}.
$$
The sum digit lift beyond k contributes q^t independently. This counts both coefficients, not the constant term alone.

## Fiber law, including residue characteristic two

Fix a realized report (s,z) mod π^k and one ordered root pair (u,v) giving it. Substitute the first root u+x and the second v−x. The product remains unchanged iff x(v−u−x)=0 mod π^k. Put d=v_π(v−u), truncated at k.

* If 2d≥k, the admissible x are exactly the multiples of π^h. Indeed for v_π(x)<h, it is less than both d and k/2, so the two factors have the same valuation and their product is nonzero mod π^k. Thus the fiber size is q^floor(k/2).
* If 2d<k, the fiber is exactly the two disjoint congruence balls centered at 0 and v−u modulo π^(k−d). When v_π(x)≠d, only the ball around zero can pass; when v_π(x)=d, the second factor must have valuation ≥k−d. Thus the fiber size is 2q^d. In this case every member of the fiber has root difference of valuation d, since it is congruent to one of the two swapped pairs beyond depth d.

For the full (s mod π^(k+t),z mod π^k) report with the roots considered mod π^(n−t), each of the above fibers has q^t lifts: lift one root freely and determine the other from the full sum. Counting ordered pairs before division, there are q^(2k−d)(1−1/q) with difference valuation d<h and q^(2k−h) with difference depth at least h. Divide each stratum by its fiber size. This proves the formula without dividing by 2 inside R, averaging over unmarked addresses, or passing to a characteristic-zero discriminant.

## What the linear prediction loses

At the common-ball boundary t=v(a−b), the linear image modulo π^n predicts q^(2n−3t) for n>2t. It counts the entire normalized sum/product rectangle. The exact ratio is `q^(−k) + [q/(2(q+1))]·(1−q^(−2h))`. It tends to q/(2(q+1)) as n−2t grows; it is already strictly smaller at every k≥1. It is not a uniform one-bit collision: close pairs have a larger fiber, including a single ball when 2d≥k. For q=2 the first six normalized counts are 3,8,28,96,368,1408. In particular a=0,b=2,t=1,n=4 gives 2·8=16 as in the source peer example.

Direct enumeration reproduced the formula over Z₂, Z₃, and Z₂[√2] through normalized depth six and W(F₄) through depth five. The ramified and unramified binary rings have the same totals at the same q, though their fixed-sum distributions need not agree. For coefficient purposes this is the first case where marked factor multiplication ceases to resemble a linear lattice but still has an exact closed report law. The theorem does not say that the released [M78287 box norm](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M78287.lean#L220-L249) supplies two linear factors, a common ball, or the entire coefficient report. Nor does it identify different primes.
