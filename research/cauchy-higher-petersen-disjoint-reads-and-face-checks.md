# Higher Petersen disjoint reads: the binary threshold and exact face reconstruction

The [four-clock law for disjoint arcs](https://github.com/eliottcassidy2000/abstract-structures/blob/4230459d45533153ee2792035fe662d0980381cb/abstract-concepts/tournament-disjoint-arc-kneser-parity-four-clock.md) concerns k=2 (one mark per pair). Use marks on all k-subsets of n labels and make the same disjointness read. For k>2 these are named simplex marks, not additional independent arcs of an ordinary tournament.

## Exact binary ranks at all sizes

For n>=2k, put t=n−2k. Wilson's integral diagonal form, applied after complementing the read index, gives diagonal entries binom(t+j,j), each with multiplicity binom(n,k−j)−binom(n,k−j−1), j=0,...,k. See [Sin's survey, §3, on Wilson and disjointness](https://arxiv.org/pdf/1401.8210#page=9) and [Wilson's original diagonal-form paper](https://www.sciencedirect.com/science/article/pii/S0195669813800467). The mod-2 read keeps exactly the summands where t and j have no common set bit. This last assertion is the ordinary binomial carry criterion, or follows by expanding (1+z)^(t+j) over F₂.

Consequently the read is invertible mod 2 exactly when

    n ≡ 2k (mod 2^(1+floor(log₂ k))).

One direction holds because no j<=k can overlap t if its low bits are zero. Conversely use the lowest nonzero bit of t as j if it lies in that range. Thus the mod-four clock is not universal: k=3 still uses modulus 4, but k=4 jumps to modulus 8. Over 2^a each diagonal slot loses min(a,v₂ binom(t+j,j)) bits, at its indicated multiplicity. The diagonal form is a basis equivalence, so these counts alone do not identify the actual marked missing directions.

## At odd order 2k+1 the missing directions have a direct name

Let C_k be the F₂-space on k-subsets. Let ∂ delete one element and sum all deletions; let δ be its transpose, which adds one element. At order n=2k+1 complementing the read index changes disjointness into the map δ:C_k→C_(k+1), exactly (no sign over F₂). The identity on C_k is

    ∂δ + δ∂ = n I = I.

For distinct elements, delete/add choices cancel in pairs; on the diagonal there are n−k ways in the first term and k ways in the second. Also δ²=0. It follows at once that the kernel is exactly im(δ:C_(k−1)→C_k), the span of single lower-face flips (toggle every k-set containing that face). The rank is binom(2k,k), either by the diagonal formula restricted to j even, or by the usual simplex recursion. More importantly **the disjoint read and the (k−1)-face parity record ∂x reconstruct the full marks by x=∂(δx)+δ(∂x)**. This is the explicit marked repair, not just a rank count.

At k=2 this is Petersen: six cycle coordinates are kept and four cut directions erased, and vertex parity repairs them. At k=3,n=7 there are 35 triangular marks, 20 are retained by disjointness, and 15 missing face directions are restored by the edge parities. The order-seven ordinary *arc* chart behaves differently: it marks 2-subsets, not 3-subsets. This distinguishes the two plausible “next” extensions of the five-site model.

Archive context: [the cyclic-attachment cube and Petersen routing](https://github.com/eliottcassidy2000/math/blob/5a14466b080734d6bec5866373899bcba0155d8a/research/cauchy-parity-solids-tournament-cube-petersen-routing.md) routes three named complement links, while the construction here describes explicitly which simplex marks must be supplied when the disjoint read loses them. Neither changes the odd-girth condition or solves a Moore existence problem.

## Two further exact checks

**Every even size pairs in rank with the next odd size, for all k.** This extends [Hardy's pairing for arcs](https://github.com/eliottcassidy2000/math/blob/1d9c15ce3be6bfc0b6f39844a45d7958660bb4cd/research/hardy-tournament-disjoint-pair-four-class-rank-pairing.md). Write N for the even size and t=N−2k. At N the allowed offsets j in the diagonal test occur in pairs 2i,2i+1 (truncated at k), because t is even. At N+1 only the first member of each allowed pair survives, because the new t+1 has its low bit set and every higher bit unchanged. But its multiplicity is the sum of the old two multiplicities: put D(N,l)=binom(N,l)−binom(N,l−1), so D(N+1,l)=D(N,l)+D(N,l−1) by Pascal. This proves rank equality even across a large change of named kernel.

**The minimum face supplement at n=2k+1 has an apex-free choice.** Only read (k−1)-faces not containing a fixed apex. There are binom(2k,k−1), exactly the nullity. Given y=∂x, its remaining entries are forced by ∂y=0: for any (k−2)-face I away from the apex, the equation at I recovers y(I∪{apex}) from all its apex-free supersets. For k=1 the supplement is just the empty-face check (global parity), with no other entries to recover. At k=3, n=7, the 15 named edges on six non-apex labels are sufficient and necessary. Also at n=2k+1 the disjoint operator squared is ∂δ after identifying complements, hence a projection; every surviving state returns after at most two reads. This last statement is about the full labeled simplex read and does not require the even-to-odd rank pairing.
