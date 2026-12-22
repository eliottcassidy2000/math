# How rare is recursive symmetry among shortest extinction listings?

From [Littlewood’s independent-branch coset tree recurrence](https://github.com/eliottcassidy2000/math/blob/8c00d1558a909fb8e0d317a1a8f7e1dccf1d6c0e/research/littlewood-shortest-extinction-coset-tree-classification.md), [Lagrange’s Hamilton listing criterion](https://github.com/eliottcassidy2000/math/blob/4f7fabcbe0891ddd42e661885ef08574c060eb12/research/lagrange-gilbreath-shortest-extinction-abelian-two-groups.md), and the independent [Gauss/Cauchy two-shore formula](https://github.com/eliottcassidy2000/math/blob/23e540572ce3d2841d12f9c809b965de3a08f8a5/research/cauchy-gilbreath-abelian-two-group-single-order-four-run-census.md).

Write R(G) for recursive coset tree listings anchored at zero, and T(G) for all shortest extinction listings anchored at zero (oriented step words). These are abstract abelian 2-group signed-walk counts, not a prime-gap lifting theorem.

**New results.** Among *non-elementary* abelian two-groups of order N=2^d>=4, the unique maximizer of R(G) is C4 × C2^(d−2). Nevertheless as N tends to infinity along these maximizers, the recursive fraction decays superexponentially:

    R(C4 × C2^(d−2)) / T(C4 × C2^(d−2))
       ~ [1/(16π N³)] (2e κ/N)^N,
    κ = 8 product_(j>=1) (1−2^(−j))^(2^(−j)) = 5.1495147282876...

So the very non-elementary group with the most recursive listings has an asymptotically vanishing recursive fraction among its own shortest words. We also refine the two-shore total:

    T(C4 × C2^m) = ((2M)!)²/(2M) [1+1/M+3/M²+O(M^(−3))],
    M=2^m.

## Hyperplane recurrence and extremal group

Let E_d=R(C2^d), E_0=1. The recursive definition and index-two character count give

    E_d = 2^(d−1)(2^d−1) E_(d−1)^2.

Every abelian group of order 2^d has at most 2^d−1 index-two subgroups, and induction on the recurrence R(G)=(|G|/2) Σ_[G:H]=2 R(H)^2 shows R(G)<=E_d, equality only for the elementary group (a non-elementary group has strictly fewer hyperplanes).

Write S_m=R(C4×C2^m). Among its index-two subgroups, one is C2^(m+1) and the other 2(2^m−1) are C4×C2^(m−1). This follows by classifying whether the character is nonzero on the elementary direct factor: if it is, eliminate one elementary coordinate regardless of its C4 value. Thus

    S_m = 2M [E_(m+1)^2+2(M−1)S_(m−1)^2], S_0=2.

Every other non-elementary group G of order 2^(m+2) has no elementary index-two subgroup: if H elementary with index two, doubling on G factors through G/H, so |2G|<=2; the nontrivial case 2G of order two forces exactly one cyclic factor C4 and all others C2. For G not of the mixed type, all index-two subgroups are non-elementary, and their number is at most 2^(m+1)−1=2M−1. By induction,

    R(G) <= 2M (2M−1) S_(m−1)^2
         < 2M [E_(m+1)^2+2(M−1) S_(m−1)^2] = S_m.

Strictness follows from E_(m+1)>S_(m−1) at m>=1. At order four there is only one non-elementary type. This proves the unique maximum in every order.

## Asymptotic size of the maximal recursive family

Unroll the elementary recurrence. With N=2^d,

    log E_d = N Σ_(j=1)^d 2^(−j) log(2^(j−1)(2^j−1))
            = N log κ − (2d+3)log 2 + O(1/N).

Here Σ_(j>d)(2j−1)2^(−j)=(2d+3)/2^d and the omitted logarithmic correction Σ_(j>d)2^(−j) log(1−2^(−j)) is O(4^(−d)). Consequently E_d~κ^N/(8N²).

Let ρ_m=S_m/E_(m+2). The exact recurrence becomes

    ρ_m = [1+2(M−1)ρ_(m−1)^2]/(4M−1), ρ_0=1/3.

For M>=2 induction gives ρ_m<=1/M: substitute ρ_(m−1)<=2/M; even the resulting numerator 1+8(M−1)/M² is <=(4M−1)/M for M>=2. (At M=2 use the exact starting ratio.) It follows that ρ_m=(1+O(1/M))/(4M−1)~1/(4M)=1/N. Therefore S_m~κ^N/(8N³).

## Second correction to the total shortest word count

The two shores modulo G[2] each have M pairs under the unique nonzero h in 2G. A crossing requires the visited prefix to be h-invariant, so every monochromatic run comprises whole pairs but their elements can be arbitrarily ordered inside that run. Put w_u=(2u)!/u!, and define A_j=[z^M](Σ_(u>=1)w_u z^u)^j. In a word starting on the first shore the two shores have j,j or j,j−1 runs. Assigning actual pairs to the runs introduces M! per shore; divide by 2M to fix the first actual point at zero. Thus the exact total is

    T = (M!)²/(2M) Σ_(j>=1) A_j (A_j+A_(j−1)).

This is the prior all-rank formula; we refine its coefficient, not claim its discovery. Let W_M be the sum of all positive composition weights of M (the sum of A_j), with W_0=1. Since

    w_u w_(M−u)/w_M = binom(M,u)/binom(2M,2u) <= 1/binom(M,u),

we have Σ_(u=1)^(M−1) w_u w_(M−u)/w_M = O(1/M). By recurrence W_M=w_M+Σ_(u=1)^(M−1) w_u W_(M−u), induction first gives W_M=O(w_M), then W_M−w_M=O(w_M/M). Summing only compositions of at least three parts introduces an extra factor O(1/M): in Σ w_u(W_(M−u)−w_(M−u)) use the uniform O(1/(M−u)), for u<=M/2, while the u>M/2 tail excludes M−1 because W_1=w_1. The remaining inverse-binomial sum starting two sites from the endpoint is O(M^(−2)). Hence Σ_(j>=3) A_j = O(w_M/M²).

In A_2 the endpoints u=1,M−1 contribute 2/(2M−1), and u=2,M−2 contribute 6/[(2M−1)(2M−3)] after division by w_M. The remaining inverse-binomial sum is O(M^(−3)). (For any fixed lower cutoff l, Σ_(u=l)^(M−l) binom(M,u)^(−1)=O(M^(−l)) by the ratio bound near the endpoints and exponential middle.) Thus

    A_2/w_M = 1/M+2/M²+O(M^(−3)).

The j=1 term of the exact total is w_M²; j=2 adds A_2 w_M+A_2². The summed j>=3 terms are O(w_M²/M³). This yields the stated 1+1/M+3/M² correction. At N=4,8,16,32 the exact T values are 2,208,314873856,33489263970753785207193600; the exact S values are 2,176,9615360,258571699539148800.

By Stirling T~2π(N/(2e))^N for N=4M. Dividing from S gives the claimed superexponentially small recursive fraction. All three counts (arbitrary shortest, one entire shore followed by the other, and recursive independent coset trees) have different scales. Almost all shortest listings use two global shore runs, yet almost none have recursive coset structure within them.

## Three archive bridges

- [S232 stabilizer-corrected prefix orbit transfer](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session232_automorphisms_20261109/README.md) distinguishes a marked stabilizer factor from ordinary orbit counts. Here the first-point anchor contributes 1/(2M) and changing stabilizers determine shortestness.
- [S256 Berggren tree and the collision of scalar H](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/05-knowledge/results/session256_chan_pak_triples_20261111/SYNTHESIS.md) separates an exact recursive physical source grammar from its much larger possible ambient count. Here a coset-tree grammar is a tiny part of even the most tree-rich non-elementary type.
- [THM-5105 exactly thin two-burst arithmetic](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/01-canon/theorems/THM-5105-two-burst-shifted-product-inverse-and-exact-dyadic-coverage.md) gives a complete count for a restricted ordered run carrier. Here the two-shore first return and second return corrections have explicitly quantifiable weights, rather than counting every possible history as recursive.

The group model remains separate from actual prime arrays. As a recursive symmetry problem it makes precise how an exact top-level splitting can coexist with overwhelming nonrecursive internal order.
