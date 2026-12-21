# One strong tournament probe recovers the exact three-party overlap

[Littlewood uses two strong probes](https://github.com/eliottcassidy2000/math/blob/91898334af5d3aab63716f575f1b097afd8512f1/research/littlewood-chan-pak-three-party-exact-count-kraft-and-strong-probes.md) for the product of the [six-vertex private-arc gate](https://github.com/eliottcassidy2000/math/blob/deeed8cb69eab7a8b165a855a79a6faa9117fe68/research/euler-chan-pak-three-party-intersection-gate.md). A divisibility register reduces this to **one** probe, at the cost of a larger host. Only the original private arcs vary; the extra vertices and orientations are public.

Let F1 be the number of Hamilton paths, and F2 the number of ordered pairs of disjoint directed paths covering the block, with either slot allowed to be empty. For a one-way order join, both counts multiply. Every path meets each block in a consecutive piece, and independently choosing the local coverings reconstructs the global covering by concatenating each slot in block order.

For the eight six-vertex gate settings in published order, exact subset DP gives

    F1:  37  29  29  17  37  33  29  23
    F2: 376 320 320 224 376 360 320 272

The F2 check is the subset sum Σ_S F1(S)F1(complement S), with F1(empty)=1. Thus the core A of m gates has h=F1(A) in [17^m,37^m], f=F2(A) divisible by 8^m, and the full overlap is v23(h).

## Three-block host and residue extraction

Join A→b→C→A with b one vertex and C any nonempty public tournament. This host is strong. Set u=F1(C), v=F2(C). A spanning path contributes as follows: neither block split, 3hu; C alone split, h(v−2u); A alone split, u(f−2h); both split, (f−2h)(v−2u). To see these cases, on either side of b the only possible order of nonempty slots is C then A, with the unique crossing dictated when both slots on that side are filled. Without a split there are three cyclic orders. Hence the observed count is

    H=(v−u)f+(3u−v)h.

If v is even and u odd, the coefficient 3u−v is a unit mod 8^m, recovering h modulo 8^m. Also H≡2uh mod v−u. If gcd(u,v)=1, the latter coefficient is a unit modulo v−u, which is odd. CRT combines the two readings of the **same** H into h modulo 8^m(v−u). Choose the public C with that product greater than 37^m−17^m, so the promised interval determines h uniquely. Reading v23(h) now gives the overlap. All modular inversions are on public parameters.

Two choices give explicit size bounds:
- Transitive C on t vertices has (u,v)=(1,2^t). Take the first t with 8^m(2^t−1)>37^m−17^m, giving about `(6+log₂(37/8))m+O(1)` total vertices, coefficient about 8.21.
- Take C to be an order join of t public copies of the gate with (37,376), giving (u,v)=(37^t,376^t), still coprime. Take the first t with 8^m(376^t−37^t)>37^m−17^m. The host uses `(6+6 log(37/8)/log(376))m+O(1)` vertices, coefficient about 7.55. Strongness comes from the three-block cycle, so C need not be internally strong.

Independent subset-DP checks on all eight one-gate inputs, with a 3-vertex transitive C and a 6-vertex gate C, respectively, give the totals 2447,2095,2095,1483,2447,2355,2095,1789 and 117659,100795,100795,71431,117659,113295,100795,86113. These agree with the formula. In both cases the probe count recovers h exactly.

This is a public decoding of one exact count, not a reduction to one residue bit or a claim of optimal added vertices. Nor does it turn a missing Hamilton-count value into a protocol. It separates the cost of the tournament interface from the communication lower bound on the decoded overlap.
