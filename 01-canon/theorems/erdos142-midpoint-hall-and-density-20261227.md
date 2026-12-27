# Two-shore midpoint blocker: sharp Hall tariff and stretched-exponential density

Let L,R,T be finite sets of integers with T free of nonconstant three-term APs. Put a=|L|, b=|R| and let h=|T intersect (L+R)| (discard unrepresented marks), E=#{(l,r):l+r in T}. A blocked pair means l+r in T. Only the midpoint graph is discussed here; for the two-ended exchange one still needs the one-point and same-shore admissibility hypotheses.

## 1. Sharp complement Hall bound

Assume 1<=a<=b. The maximum matching of **unblocked** pairs has size at least

    a - floor(h/b).

This is sharp for every 0<=h<=ab, not merely in order of magnitude. In particular if both shores have size m and at most m represented old midpoints, the complement has a matching of size at least m-1. For h<m it has a perfect matching.

Proof: in a completely blocked rectangle U x V the sum map is injective. Indeed equal sums on opposite corners force the other two sums to be a nonconstant AP with this sum, which T forbids. Thus |U||V|<=h. By the deficiency form of Hall's theorem, a complement matching of size a-d has a witness U of size s>=d with |N(U)|=s-d when d>0. Its blocked rectangle with V=R\N(U) has size s(b-s+d). On d<=s<=a this is concave with endpoint minimum min(db,a(b-a+d))=db, since (a-d)(b-a)>=0. Hence db<=h. In the balanced h=m case with deficiency one, for m>=2 equality forces a whole blocked row or column (there is no intermediate s with s(m-s+1)<=m).

Sharp realization: choose L={5^i:0<=i<a}, R={5^(a+j):0<=j<b}, and T the sums of d=floor(h/b) whole rows plus the first h-db cells of the next row if needed. Every sum is distinct, and every sum has only 0,1 base-five digits, so T is AP-free without carry. The d full rows prevent a larger complement matching and the theorem guarantees equality. Both shores are themselves AP-free. Scale all sets by two, translate the shores by opposite very large constants, and use T/2 after scaling as the old set. Both shores are far outside and narrow relative to their separation, so no additional mixed old progression arises except the intended midpoint graph, and no single exterior insertion is blocked by two old points.

**Do not invert this matching claim.** A matching OF blocked pairs can saturate both shores using only one midpoint: take L=-R for any m-point AP-free R in a sufficiently narrow distant positive interval and T={0}. The graph is exactly a perfect matching. Every union of simultaneously admissible endpoints then has size at most m, although only m of m² possible cross pairs are blocked. A matching of unblocked pairs also is not a guarantee that all endpoints of all its pairs can simultaneously be added.

## 2. Stronger than constant-density rectangle bounds

There are absolute c,C>0 such that, for n=max(a,b,h)>=2,

    E <= C n² exp(-c (log n)^(1/9)).

Consequently, when a,b,h are all at most m, and a,b are comparable to m, the blocked density tends to zero at a stretched-exponential logarithmic rate, independently of the integer diameters. The finite harmonic second-moment bound remains useful at small size.

Write delta=E/n²>0. The cross additive energy E(T,R)=sum_z r_{T-R}(z)² is at least E²/a by Cauchy on L: every edge contributes a representation t-r=l. Also E(T,R)²<=E(T) E(R) by Cauchy on difference multiplicities, with E(R)<=b³. Thus E(T)>=E⁴/(a²b³)>=delta⁴ n³>=delta⁴ h³. Each t accounts for at most n edges, so h>=delta n.

Apply the energy form of Balog–Szemerédi–Gowers, in the quantitative [Reiher–Schoen theorem](https://arxiv.org/abs/2308.10245) with epsilon=1/2, to T, with K=delta^(-4). There exists S subset T, s=|S|>=delta² h/2>=delta³ n/2, satisfying |S-S|<=C0 delta^(-16)s. Set K'=C0 delta^(-16)>=1. Plünnecke–Ruzsa yields |2S-2S|<=K'^4 s (the difference-doubling form; e.g. Lemma 9 in https://arxiv.org/pdf/1002.2554).

For clarity, a direct diameter-free model suffices, with no invocation of an unspecified Freiman embedding. Let M=8|2S-2S|+1. Choose theta in [0,1) avoiding ||theta d||<=2/M for every nonzero d in 2S-2S. Each excluded set has measure 4/M because multiplication by a nonzero integer preserves Haar measure, and their union has measure <1/2. Map x to floor(M{theta x}), an integer in [0,M-1]. Distinct x,y cannot collide (a collision would give ||theta(x-y)||<1/M). If three images form a nonconstant 3-AP, the floor errors give ||theta(x+z-2y)||<2/M, forcing x+z=2y, impossible in S. In particular the image is AP-free, of density s/M >= c0 delta^64.

Apply [Bloom–Sisask's improvement of Kelley–Meka](https://arxiv.org/abs/2309.02353): r_3(M)/M<=C1 exp(-c1(log M)^(1/9)). If delta<n^(-1/6) the desired bound follows immediately by increasing C; otherwise M>=s>=sqrt(n)/2. Comparing the two density bounds and taking 64th roots proves the stated result. This uses published quantitative theorems, not an assumed extremal asymptotic for r_3.

In the balanced scale the exponent cannot simply be replaced by a fixed negative power of m. Let S be a Behrend AP-free subset of [1,N] of size m>=N exp(-O(sqrt(log N))). Take L=R=S. As a translate T=S+t ranges over the at most 3N possible shifts that can hit L+R, the total number of edges over these shifts is m³. One shift thus gives E>=m³/(3N)=m² exp(-O(sqrt(log m))). Discard unrepresented sums; h<=m. Here all three sets are AP-free. This provides infinitely large examples and the same far-separated physical shores by scaling/translating. It does not assert the optimal logarithmic exponent.

A direct mixed-batch corollary: if delta_b=E/(ab), choose r<=a rows of smallest degree. Their total blocked neighborhood has size at most r delta_b b. Thus for r=min(a,floor(1/(2delta_b))) (or r=a when E=0) at least b/2 right endpoints are compatible with ALL r chosen left endpoints. When balanced and h=O(m), this gives a growing fully unblocked rectangle with one shore of size at least exp(c' (log m)^(1/9)) for sufficiently large m. It still need not exceed the maximum one-shore insertion count; the perfect blocked matching is an explicit obstruction.

## 3. Replay and archive bridges

Exact bipartite maximum matching was checked for all 162,409 nonempty pairs of subsets of {0,1,2,3,4} and all AP-free sum sets of {0,...,8}; 9,099 nonzero deficiencies attained the floor tariff. All 360 combinations 1<=a<=5, a<=b<=7, 0<=h<=ab passed the base-five sharpness construction. The proofs do not depend on the census.

- [Near-full harmonic midpoint rectangle](https://github.com/eliottcassidy2000/each-problem/commit/ff8a5a837031762e1a90fc06336419398da27d95): its missing-corner charge controls total collision energy. The Hall witness instead forces an entire collision-free rectangle and the inverse theorem controls dense partial rectangles.
- [Window-free exterior population cap](https://github.com/eliottcassidy2000/each-problem/commit/d9096f72683fa8696f0d8f13734284ae7bdf676f): the circle map there creates an AP-free subset of an arbitrary population; here the circle map preserves nonexistence of APs on a small-doubling subset via a union bound over distinct differences. The two algorithms address different directions.
- [Behrend-scale clone amplification, Erdős #600](https://github.com/eliottcassidy2000/math/commit/64d2b803869232fd547721de454625a7fc213e0e): the AP-free alphabet also gives nearly quadratic triangle incidence, with no extra triangles. The shift-averaged lower bound above provides the related nearly quadratic midpoint incidence, but neither matches the stretched-exponential upper exponent.
- [Farey rectangle reach, HYP-3743](https://github.com/eliottcassidy2000/math/commit/45b7ca3235c4320fa321153560e68db7e218ee95): distinguishes literal grid size and distinct addresses; here a completely blocked rectangle has precisely no address collisions. This is the shared counting mechanism, not a transfer of the modular coverage claim.

No signed mean, cheap-batch supply, or Erdős #142 asymptotic is established. The new density conclusion distinguishes a sparse obstruction graph from its ability to have a full matching.
