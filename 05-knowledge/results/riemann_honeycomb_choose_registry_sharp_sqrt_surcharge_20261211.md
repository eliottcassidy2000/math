# Choosing the better honeycomb registry: the worst extra clearance price is 2√n

Write D(n,r) for the detour from 0 to r+1 on the n-clock with moves −r and r+1, deleting only the marked move from 0. Here r,s=n−r≥2. The row-aligned area slope is (2n−1+D(n,r))/√3. [The fixed-registry optimum](https://github.com/eliottcassidy2000/math/blob/34e001533f361d5a757044c25eb3058e8eea3c7f/05-knowledge/results/hadamard_two_stretch_clearance_forbidden_contact_arithmetic_20261211.md) can have a linear surcharge. But one can exchange the two stretched directions without changing the unmarked graph. Define B(n,r)=min(D(n,r),D(n,n−r)). Then

    B(n,r) ≤ 1 + 2√n,
    limsup_{n→∞} max_{2≤r≤n−2} B(n,r)/√n = 2.

The lower bound is explicit: for every h≥4, n=h(4h+1), r=2h, the better-registry surcharge is exactly 4h−1. These statements concern the two ordered row-aligned registries; they do not minimize over all possible embeddings.

## The signed lattice and the upper bound

Let a count marked moves and b unmarked moves. The endpoint congruence becomes

    jr+t ≡ 0 (mod n),    j=a−b−1,    t=a−1,
    a+b=2t+1−j.

Thus the carrier is an index-n lattice in (j,t). Exchanging the two directions replaces r by −r mod n. This makes either sign of the t-coordinate available when j is fixed.

Take the diamond |j|+2|t|≤R. Its area is R². If R>2√n, the half-sized diamond has area greater than the lattice covolume n; two of its points have the same image in the quotient torus, so their nonzero difference lies in the original diamond and in the lattice. Taking the limit gives R=2√n. A nonzero point of this size cannot have j=0, since then n divides t. Negate both coordinates to make j=−q<0; if t<0, exchange the registries and replace t by −t. Now choose a=t+1 and b=t+q, which satisfy b≥a≥1 and give length 1+2t+q≤1+2√n.

We must check that this lattice point gives a path, not just an endpoint. The [winding-and-gcd decoder](https://github.com/eliottcassidy2000/math/blob/9059a2536fa612e0cd73053c96a370f3cdb8f4fc/05-knowledge/results/riemann_honeycomb_clearance_winding_gcd_exact_20261211.md) does so. If g=gcd(n,r+1)>1, the endpoint forces b divisible by g; take one unmarked move, all marked moves while outside the source coset modulo g, then the remaining unmarked moves. In the unit case the normalized moves are +c (unmarked) and −1 (marked). The proposed net lift is Y=cb−a≥0 because b≥a and c≥1. Its congruence forces Y≥n−1. Of all paths to that lift, construct one with b₀=ceil(Y/c) unmarked moves and a₀=cb₀−Y<c marked moves, all of the latter directly after the first unmarked move. To realize the original counts, prepend b−b₀ copies of the legal cycle (+c)(−1)^c. Each returns to zero without taking the deleted departure. This proves the stated upper bound.

## A near-critical family, exact in the better registry

Let n=h(4h+1), r=2h and h≥4. In both registries the endpoint forces t divisible by h. Since t≥−1, write t=kh with k≥0. Then 2j≡±k mod (4h+1) and j≤t (because b≥0).

* k=0: j=0 is the deleted move a=1,b=0, and otherwise the length is at least 4h+2.
* k=1: neither least positive representative (2h or 2h+1) is ≤h. Thus j≤−2h and the length is at least 4h+1.
* k=2: the largest permitted j is at most 1, so the length is at least 4h.
* k=3: the largest permitted j is 2h+2, giving length at least 4h−1.
* k≥4: 2t+1−j≥t+1≥4h+1.

The k=3 lower bound is attained in the swapped registry by a=3h+1, b=h−2 (j=2h+2). Its endpoint follows from 2j≡3 mod (4h+1). If the marked step is nonunit, realize the counts by the same coset construction. Otherwise c is the least positive solution to (1−2h)c≡−2h mod n. Reducing modulo h gives h|c, and c=h would require 4h+1 to divide 2h−3, which it does not. So c≥2h, hence cb−a≥0 for h≥4. The winding construction above applies. Finally (4h−1)/√[h(4h+1)]→2.

This is a geometry-of-numbers dictionary entry: the directed missing-contact problem has a legal short route because choosing the better chart turns a signed lattice point into nonnegative move counts that can actually be ordered. Pure congruence alone does not establish that.
